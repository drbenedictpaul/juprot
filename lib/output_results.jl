# Filename: lib/output_results.jl

using CSV
using DataFrames
using Plots
using Printf

function _html_escape(s::AbstractString)
    return replace(String(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;", "'" => "&#39;")
end

function _natural_sort_key(s::AbstractString)
    # Extract chain/prefix and all integers for clean natural ordering (e.g. "MAN 2" < "MAN 10", "Ring 2" < "Ring 10")
    nums = [parse(Int, m.match) for m in eachmatch(r"-?\d+", s)]
    letters = lowercase(replace(String(s), r"-?\d+" => ""))
    return (letters, isempty(nums) ? 0 : first(nums), length(nums) >= 2 ? nums[2] : 0, String(s))
end

function _residue_sort_key(rk::AbstractString)
    parts = split(strip(String(rk)))
    if length(parts) >= 3
        ch = String(parts[1])
        resn = String(parts[2])
        resi = something(tryparse(Int, parts[3]), 0)
        return (ch, resi, resn)
    elseif length(parts) == 2
        resn = String(parts[1])
        resi = something(tryparse(Int, parts[2]), 0)
        return ("", resi, resn)
    else
        return ("", 0, String(rk))
    end
end

function _interaction_color(itype::AbstractString)
    t = lowercase(String(itype))
    if occursin("hydrogen", t)
        return :blue
    elseif occursin("hydrophobic", t)
        return :orange
    elseif occursin("salt", t)
        return :red
    elseif occursin("stacking", t)
        return :green
    elseif occursin("cation", t)
        return :limegreen
    elseif occursin("halogen", t)
        return :purple
    elseif occursin("water", t)
        return :deepskyblue
    elseif occursin("metal", t)
        return :gray
    else
        return :black
    end
end

function _interaction_hex_color(itype::AbstractString)
    t = lowercase(String(itype))
    if occursin("hydrogen", t)
        return "#0056b3"
    elseif occursin("hydrophobic", t)
        return "#d96b00"
    elseif occursin("salt", t)
        return "#c82333"
    elseif occursin("stacking", t)
        return "#1e7e34"
    elseif occursin("cation", t)
        return "#2e8b57"
    elseif occursin("halogen", t)
        return "#6f42c1"
    elseif occursin("water", t)
        return "#0086b3"
    elseif occursin("metal", t)
        return "#5a6268"
    else
        return "#333333"
    end
end

function _interaction_priority(itype::AbstractString)
    t = lowercase(String(itype))
    if occursin("hydrogen", t); return 1
    elseif occursin("salt", t); return 2
    elseif occursin("stacking", t); return 3
    elseif occursin("cation", t); return 4
    elseif occursin("halogen", t); return 5
    elseif occursin("metal", t); return 6
    elseif occursin("hydrophobic", t); return 7
    elseif occursin("water", t); return 8
    else; return 9
    end
end

function _get_display_label(data::Dict)
    lm = get(data, :ligand_data, Dict())
    lbl = get(lm, "display_label", "")
    return isempty(lbl) ? string(get(data, :ligand_resname, "Ligand")) : string(lbl)
end

function _get_short_label(data::Dict)
    lm = get(data, :ligand_data, Dict())
    lbl = get(lm, "short_label", "")
    return isempty(lbl) ? string(get(data, :ligand_resname, "Ligand")) : string(lbl)
end

# --- 1. COMPARISON & SAVING ---
function compare_and_save_results(complex_results, first_key, second_key, comparison_csv_path, detailed_csv_path, plot_path)
    det_df = DataFrame(
        Complex_Source = String[],
        Interaction_Type = String[],
        Protein_Chain = String[],
        Protein_Residue = String[],
        Protein_Atom = String[],
        Ligand_Unit = String[],
        Ligand_Atom = String[],
        Distance_Angstrom = Float64[]
    )

    for key in (first_key, second_key)
        if !haskey(complex_results, key); continue; end
        data = complex_results[key]
        if haskey(data, :hbonds) && !isempty(data[:hbonds])
            for d in data[:hbonds]
                p_chain = isempty(d.prot_chain) ? "_" : string(d.prot_chain)
                p_res = "$(d.prot_resn) $(d.prot_resi)"
                p_atom = hasproperty(d, :prot_atom) ? string(d.prot_atom) : ""
                l_unit = hasproperty(d, :lig_unit_label) ? string(d.lig_unit_label) : string(get(data, :ligand_resname, ""))
                l_atom = hasproperty(d, :lig_atom) ? string(d.lig_atom) : ""
                dist_val = hasproperty(d, :distance) ? round(Float64(d.distance), digits=2) : 0.0
                push!(det_df, (
                    string(key),
                    string(d.type),
                    p_chain,
                    p_res,
                    p_atom,
                    l_unit,
                    l_atom,
                    dist_val
                ))
            end
        end
    end

    CSV.write(detailed_csv_path, det_df)

    res1 = get(complex_results[first_key], :interacting_residues, Dict{String, Int}())
    res2 = get(complex_results[second_key], :interacting_residues, Dict{String, Int}())
    all_res = union(keys(res1), keys(res2))

    cdf = DataFrame(Residue=String[], C1=Int[], C2=Int[], Total=Int[])
    for res in all_res
        c1 = get(res1, res, 0)
        c2 = get(res2, res, 0)
        push!(cdf, (res, c1, c2, c1 + c2))
    end
    sort!(cdf, :Total, rev=true)
    CSV.write(comparison_csv_path, cdf)
end

# --- 2. STACKED CHART ---
function generate_stacked_chart(cr, fk, sk, output_path)
    all_residues = Set{String}()

    function get_res_data(key)
        counts = Dict{String, Dict{String, Int}}()
        for d in cr[key][:hbonds]
            c_display = isempty(d.prot_chain) ? "_" : d.prot_chain
            rk = "$(c_display) $(d.prot_resn) $(d.prot_resi)"
            push!(all_residues, rk)
            t = string(d.type)
            if !haskey(counts, rk); counts[rk] = Dict{String, Int}(); end
            counts[rk][t] = get(counts[rk], t, 0) + 1
        end
        return counts
    end

    data1 = get_res_data(fk)
    data2 = get_res_data(sk)
    sorted_res = sort(collect(all_residues), by=_residue_sort_key)

    if isempty(sorted_res)
        p = plot(title="No Interactions Detected", framestyle=:box)
        savefig(p, output_path)
        return
    end

    int_types = [
        "Hydrogen Bond", "Hydrophobic", "Salt Bridge", "Pi-Stacking",
        "Pi-Cation", "Halogen Bond", "Water Bridge", "Metal Complex"
    ]
    type_colors = Dict(
        "Hydrogen Bond" => :blue,
        "Hydrophobic" => :orange,
        "Salt Bridge" => :red,
        "Pi-Stacking" => :green,
        "Pi-Cation" => :limegreen,
        "Halogen Bond" => :purple,
        "Water Bridge" => :deepskyblue,
        "Metal Complex" => :gray
    )

    function build_matrix(data_dict)
        y_vals = Dict{String, Vector{Int}}()
        for t in int_types
            y_vals[t] = [get(get(data_dict, r, Dict()), t, 0) for r in sorted_res]
        end
        return y_vals
    end

    y1 = build_matrix(data1)
    y2 = build_matrix(data2)

    function make_subplot(y_data, title_str)
        p = plot(title=title_str, xrotation=45, legend=:outertopright, ylabel="Count", xtickfontsize=7)
        active_types = [t for t in int_types if sum(y_data[t]) > 0]
        if isempty(active_types)
            bar!(p, sorted_res, zeros(length(sorted_res)), label="")
        else
            mat = hcat([y_data[t] for t in active_types]...)
            cols = reshape([get(type_colors, t, :black) for t in active_types], 1, :)
            labels = reshape(active_types, 1, :)
            bar!(p, sorted_res, mat, label=labels, color=cols)
        end
        return p
    end

    t1 = "Complex 1: $(_get_short_label(cr[fk]))"
    t2 = "Complex 2: $(_get_short_label(cr[sk]))"
    p1 = make_subplot(y1, t1)
    p2 = make_subplot(y2, t2)
    final_plot = plot(p1, p2, layout=(2, 1), size=(1050, 820), margin=10Plots.mm)
    savefig(final_plot, output_path)
end

# --- 3. ANALYTICAL SUMMARY ---
function print_analytical_summary(io, cr, fk, sk)
    r1 = cr[fk]; r2 = cr[sk]
    l1 = get(r1, :hbonds, []); l2 = get(r2, :hbonds, [])
    c1 = length(l1); c2 = length(l2)

    println(io, "=== Comparative Analysis Summary ===")
    println(io, "Complex 1: $(_get_display_label(r1))")
    println(io, "Complex 2: $(_get_display_label(r2))")
    println(io, "Total Interactions: $c1 (First) vs $c2 (Second)")
    if c1 > 0 && c2 > 0
        println(io, "Fold Change: $(round(c2/c1, digits=2))-fold (C2 vs C1)")
    end

    count_types(list) = begin
        d = Dict{String, Int}()
        for i in list; d[string(i.type)] = get(d, string(i.type), 0) + 1; end
        return d
    end
    t1 = count_types(l1); t2 = count_types(l2)
    println(io, "\n--- Breakdown by Interaction Type ---")
    println(io, rpad("Type", 20) * " | " * rpad("Complex 1", 10) * " | " * "Complex 2")
    println(io, "-"^48)
    for t in sort(collect(union(keys(t1), keys(t2))))
        println(io, rpad(t, 20) * " | " * rpad(string(get(t1, t, 0)), 10) * " | " * string(get(t2, t, 0)))
    end

    println(io, "\n--- Significant Residue Differences ---")
    normalize_residues(rd) = begin
        n = Dict{String, Int}()
        for (k, c) in rd
            p = split(k)
            if length(p) >= 2
                nk = "$(p[end-1]) $(p[end])"
                n[nk] = get(n, nk, 0) + c
            end
        end
        return n
    end
    n1 = normalize_residues(r1[:interacting_residues])
    n2 = normalize_residues(r2[:interacting_residues])
    all_keys = sort(collect(union(keys(n1), keys(n2))), by=x -> something(tryparse(Int, split(x)[end]), 0))

    changes = false
    for res in all_keys
        v1 = get(n1, res, 0); v2 = get(n2, res, 0)
        if v1 != v2
            changes = true
            if v1 == 0
                println(io, "  [GAINED]  $res: 0 -> $v2")
            elseif v2 == 0
                println(io, "  [LOST]    $res: $v1 -> 0")
            else
                println(io, "  [CHANGED] $res: $v1 -> $v2")
            end
        end
    end
    if !changes
        println(io, "  No residue-level changes observed.")
    end

    # New v3 Section: Ligand Subunit / Monosaccharide Breakdown
    println(io, "\n--- Ligand Subunit / Monosaccharide Breakdown ---")
    function print_subunit_block(title_str, list)
        println(io, title_str)
        if isempty(list)
            println(io, "  (No interacting ligand subunits detected)")
            return
        end
        unit_counts = Dict{String, Int}()
        unit_residues = Dict{String, Set{String}}()
        for d in list
            ulbl = hasproperty(d, :lig_unit_label) ? string(d.lig_unit_label) : "Ligand"
            ch = isempty(d.prot_chain) ? "_" : string(d.prot_chain)
            pr = "$(ch) $(d.prot_resn) $(d.prot_resi)"
            unit_counts[ulbl] = get(unit_counts, ulbl, 0) + 1
            push!(get!(unit_residues, ulbl, Set{String}()), pr)
        end
        for u in sort(collect(keys(unit_counts)), by=_natural_sort_key)
            cnt = unit_counts[u]
            res_list = sort(collect(unit_residues[u]), by=_residue_sort_key)
            plural = cnt == 1 ? "interaction" : "interactions"
            println(io, "  $(rpad(u, 22)) : $(cnt) $(plural) -> $(join(res_list, ", "))")
        end
    end

    print_subunit_block("Complex 1 ($(_get_display_label(r1))):", l1)
    print_subunit_block("Complex 2 ($(_get_display_label(r2))):", l2)
end

# --- 4. 2D SPATIAL MAP ---
function generate_2d_network_map(cr, fk, sk, output_path)
    function get_protein_geometry(pdb_path, lig_name, lig_meta, interaction_list)
        # Track interacting protein residues by (chain, resi) to support homodimers
        target_keys = Dict{Tuple{String, Int}, String}()
        fallback_coords = Dict{Tuple{String, Int}, Tuple{Float64, Float64}}()
        for i in interaction_list
            ch = isempty(i.prot_chain) ? "_" : string(i.prot_chain)
            k = (ch, i.prot_resi)
            target_keys[k] = string(i.prot_resn)
            if hasproperty(i, :prot_coords) && !haskey(fallback_coords, k)
                fallback_coords[k] = (Float64(i.prot_coords[1]), Float64(i.prot_coords[2]))
            end
        end

        res_coords = Dict{Tuple{String, Int}, Tuple{String, Float64, Float64}}()
        fallback_lig_pts = Tuple{Float64, Float64}[]
        lig_target_resi = get(lig_meta, "resi", 0)
        lig_hetid = string(get(lig_meta, "hetid", lig_name))

        for line in eachline(pdb_path)
            if startswith(line, "ENDMDL"); break; end
            if startswith(line, "ATOM") || startswith(line, "HETATM")
                try
                    if length(line) < 46; continue; end
                    resi = tryparse(Int, line[23:26])
                    if resi === nothing; continue; end
                    atom_name = strip(line[13:16])
                    res_name = strip(line[17:20])
                    chain = length(line) >= 22 && !isspace(line[22]) ? string(line[22]) : "_"
                    x = parse(Float64, line[31:38])
                    y = parse(Float64, line[39:46])

                    if startswith(line, "HETATM") && ((resi == lig_target_resi && lig_target_resi != 0) || res_name == lig_hetid)
                        push!(fallback_lig_pts, (x, y))
                    end

                    if atom_name == "CA"
                        # Exact chain match first, or docked empty-chain fallback ("_" / PLIP "A")
                        if haskey(target_keys, (chain, resi))
                            res_coords[(chain, resi)] = (res_name, x, y)
                        elseif chain == "_" && haskey(target_keys, ("A", resi)) && !haskey(res_coords, ("A", resi))
                            res_coords[("A", resi)] = (res_name, x, y)
                        elseif haskey(target_keys, ("_", resi)) && !haskey(res_coords, ("_", resi))
                            res_coords[("_", resi)] = (res_name, x, y)
                        end
                    end
                catch
                    continue
                end
            end
        end

        # Ensure every interacting residue has a 2D position even if CA was missing
        for (k, resn) in target_keys
            if !haskey(res_coords, k) && haskey(fallback_coords, k)
                fc = fallback_coords[k]
                res_coords[k] = (resn, fc[1], fc[2])
            end
        end

        return (res_coords, fallback_lig_pts)
    end

    active_types = Set{String}()
    any_multi_unit = false

    function create_subplot(key, prefix_title)
        data = cr[key]
        interactions = get(data, :hbonds, [])
        lig_meta = get(data, :ligand_data, Dict())
        units = get(lig_meta, "units", [])
        edges = get(lig_meta, "edges", [])
        is_multi = get(lig_meta, "is_multi_unit", length(units) > 1)
        if is_multi; any_multi_unit = true; end

        (res_coords, fallback_lig_pts) = get_protein_geometry(data[:original_path], data[:ligand_resname], lig_meta, interactions)

        for d in interactions
            push!(active_types, string(d.type))
        end

        short_lbl = _get_short_label(data)
        plt = plot(
            title = "$(prefix_title): $(short_lbl)",
            titlefontsize = 10,
            framestyle = :box,
            aspect_ratio = :equal,
            xlabel = "X (Å)",
            ylabel = "Y (Å)",
            legend = false
        )

        # Collect coordinates for proportional label offset & axis padding
        all_x = Float64[]
        all_y = Float64[]
        for (_, (_, rx, ry)) in res_coords
            push!(all_x, rx); push!(all_y, ry)
        end

        # Determine ligand unit positions (primary: ligand_meta["units"], fallback: PDB centroid)
        unit_pos = Dict{String, Tuple{Float64, Float64}}()
        if !isempty(units)
            for u in units
                unit_pos[u.label] = (Float64(u.x), Float64(u.y))
                push!(all_x, Float64(u.x)); push!(all_y, Float64(u.y))
            end
        elseif !isempty(fallback_lig_pts)
            lx = sum(p[1] for p in fallback_lig_pts) / length(fallback_lig_pts)
            ly = sum(p[2] for p in fallback_lig_pts) / length(fallback_lig_pts)
            push!(all_x, lx); push!(all_y, ly)
        else
            push!(all_x, 0.0); push!(all_y, 0.0)
        end

        span_x = isempty(all_x) ? 10.0 : (maximum(all_x) - minimum(all_x))
        span_y = isempty(all_y) ? 10.0 : (maximum(all_y) - minimum(all_y))
        plot_span = max(span_x, span_y, 10.0)
        # Proportional label offset (~5% of plot span, clamped cleanly)
        label_offset = clamp(0.05 * plot_span, 1.2, 6.0)
        unit_label_offset = clamp(0.035 * plot_span, 0.9, 4.0)

        distinct_prot_chains = Set(k[1] for k in keys(res_coords))
        show_prot_chain = length(distinct_prot_chains) > 1

        if !is_multi
            # --- SINGLE-UNIT SMALL-MOLECULE MODE (Backwards-compatible yellow star) ---
            lx, ly, has_geom = if !isempty(units)
                (Float64(units[1].x), Float64(units[1].y), true)
            elseif !isempty(fallback_lig_pts)
                (sum(p[1] for p in fallback_lig_pts) / length(fallback_lig_pts),
                 sum(p[2] for p in fallback_lig_pts) / length(fallback_lig_pts), true)
            else
                (0.0, 0.0, false)
            end

            # Draw dashed interaction lines first
            for (pk, (resn, rx, ry)) in res_coords
                my_ints = [d for d in interactions if (isempty(d.prot_chain) ? "_" : string(d.prot_chain)) == pk[1] && d.prot_resi == pk[2]]
                sort!(my_ints, by = d -> _interaction_priority(d.type))
                itype = isempty(my_ints) ? "Other" : string(my_ints[1].type)
                col = _interaction_color(itype)
                plot!(plt, [lx, rx], [ly, ry], line=(1.2, :dash, col), label="")
                scatter!(plt, [rx], [ry], marker=:circle, markersize=7, color=col, markerstrokecolor=:black, markerstrokewidth=0.6, label="")

                dx, dy = rx - lx, ry - ly
                len = sqrt(dx*dx + dy*dy)
                if len > 1e-6; dx /= len; dy /= len; else; dx, dy = 0.0, 1.0; end
                plbl = show_prot_chain ? "$(pk[1]):$(resn)$(pk[2])" : "$(resn)$(pk[2])"
                annotate!(plt, rx + dx * label_offset, ry + dy * label_offset, Plots.text(plbl, 7, :black))
            end

            # Draw ligand yellow star on top
            scatter!(plt, [lx], [ly], marker=:star5, markersize=13, color=has_geom ? :yellow : :gray, markerstrokecolor=:black, label="")
            if !has_geom
                annotate!(plt, lx, ly + label_offset, Plots.text("Ligand Geometry Missing", 7, :red))
            end
        else
            # --- MULTI-UNIT MODE (Composite Glycan / Multi-Site / Multi-Ring Docked Glycan) ---
            # 1. Covalent topology connector lines between adjacent sugar/ring units
            for (u1, u2) in edges
                if haskey(unit_pos, u1) && haskey(unit_pos, u2)
                    (x1, y1) = unit_pos[u1]
                    (x2, y2) = unit_pos[u2]
                    plot!(plt, [x1, x2], [y1, y2], line=(2.2, :solid, :gray55), label="")
                end
            end

            # 2. Group interactions by (protein_residue_key, ligand_unit_label)
            pair_types = Dict{Tuple{Tuple{String, Int}, String}, Vector{String}}()
            prot_primary_type = Dict{Tuple{String, Int}, String}()
            prot_connected_units = Dict{Tuple{String, Int}, Vector{Tuple{Float64, Float64}}}()
            interacting_units = Set{String}()

            for d in interactions
                pk = (isempty(d.prot_chain) ? "_" : string(d.prot_chain), d.prot_resi)
                ulbl = hasproperty(d, :lig_unit_label) ? string(d.lig_unit_label) : ""
                push!(interacting_units, ulbl)
                push!(get!(pair_types, (pk, ulbl), String[]), string(d.type))
                if !haskey(prot_primary_type, pk) || _interaction_priority(d.type) < _interaction_priority(prot_primary_type[pk])
                    prot_primary_type[pk] = string(d.type)
                end
                if haskey(unit_pos, ulbl)
                    push!(get!(prot_connected_units, pk, Tuple{Float64, Float64}[]), unit_pos[ulbl])
                end
            end

            # Draw dashed interaction lines from each specific sugar/ring unit centroid to each contacting protein CA
            for ((pk, ulbl), tlist) in pair_types
                if haskey(res_coords, pk) && haskey(unit_pos, ulbl)
                    (_, rx, ry) = res_coords[pk]
                    (ux, uy) = unit_pos[ulbl]
                    sort!(tlist, by = _interaction_priority)
                    col = _interaction_color(tlist[1])
                    plot!(plt, [ux, rx], [uy, ry], line=(1.3, :dash, col), label="")
                end
            end

            # 3. Draw protein residue nodes and proportionally offset labels
            global_ux = isempty(units) ? 0.0 : sum(Float64(u.x) for u in units) / length(units)
            global_uy = isempty(units) ? 0.0 : sum(Float64(u.y) for u in units) / length(units)

            for (pk, (resn, rx, ry)) in res_coords
                col = _interaction_color(get(prot_primary_type, pk, "Other"))
                scatter!(plt, [rx], [ry], marker=:circle, markersize=6.5, color=col, markerstrokecolor=:black, markerstrokewidth=0.6, label="")

                conn = get(prot_connected_units, pk, Tuple{Float64, Float64}[])
                ref_x, ref_y = if !isempty(conn)
                    (sum(p[1] for p in conn) / length(conn), sum(p[2] for p in conn) / length(conn))
                else
                    (global_ux, global_uy)
                end
                dx, dy = rx - ref_x, ry - ref_y
                len = sqrt(dx*dx + dy*dy)
                if len > 1e-6; dx /= len; dy /= len; else; dx, dy = 0.0, 1.0; end
                plbl = show_prot_chain ? "$(pk[1]):$(resn)$(pk[2])" : "$(resn)$(pk[2])"
                prot_font_sz = length(res_coords) > 15 ? 6 : 7
                annotate!(plt, rx + dx * label_offset, ry + dy * label_offset, Plots.text(plbl, prot_font_sz, :black))
            end

            # 4. Draw sugar / ring subunit nodes on top so glycan topology stands out clearly
            for u in units
                ux, uy = Float64(u.x), Float64(u.y)
                is_contacting = u.label in interacting_units
                node_col = is_contacting ? :gold : :khaki1
                stroke_col = is_contacting ? :black : :gray45
                msize = is_contacting ? 10 : 8
                scatter!(plt, [ux], [uy], marker=:hexagon, markersize=msize, color=node_col, markerstrokecolor=stroke_col, markerstrokewidth=1.1, label="")
                annotate!(plt, ux, uy + unit_label_offset, Plots.text(u.short_label, 7, is_contacting ? :black : :gray35))
            end
        end

        # Pad axes cleanly so edge labels never clip
        if !isempty(all_x) && !isempty(all_y)
            pad = max(0.18 * plot_span, 3.0)
            xlims!(plt, minimum(all_x) - pad, maximum(all_x) + pad)
            ylims!(plt, minimum(all_y) - pad, maximum(all_y) + pad)
        end

        return plt
    end

    p1 = create_subplot(fk, "Complex 1")
    p2 = create_subplot(sk, "Complex 2")

    # Shared bottom legend
    l = plot(framestyle=:none, grid=false, ticks=false, showaxis=false, legend=:top, legend_columns=5, legendfontsize=8)
    legend_entries = [
        ("Hydrogen Bond", "H-Bond", :blue),
        ("Hydrophobic", "Hydrophobic", :orange),
        ("Salt Bridge", "Salt Bridge", :red),
        ("Pi-Stacking", "Pi-Stacking", :green),
        ("Water Bridge", "Water Bridge", :deepskyblue),
        ("Pi-Cation", "Pi-Cation", :limegreen),
        ("Halogen Bond", "Halogen", :purple),
        ("Metal Complex", "Metal", :gray)
    ]
    for (full_t, short_t, col) in legend_entries
        if full_t in ("Hydrogen Bond", "Hydrophobic", "Salt Bridge", "Pi-Stacking", "Water Bridge") || (full_t in active_types)
            plot!(l, [NaN], [NaN], label=short_t, color=col, lw=2, linestyle=:dash)
        end
    end
    if any_multi_unit
        scatter!(l, [NaN], [NaN], label="Sugar / Ring Unit", marker=:hexagon, markersize=7, color=:gold, markerstrokecolor=:black)
        plot!(l, [NaN], [NaN], label="Covalent Link", color=:gray55, lw=2, linestyle=:solid)
    end

    final = plot(p1, p2, l, layout=@layout([a b; c{0.14h}]), size=(1100, 660), margin=5Plots.mm)
    savefig(final, output_path)
end

# --- 5. HTML TABLES ---
function generate_interaction_tables(cr, fk, sk)
    function make_table(key)
        interactions = get(cr[key], :hbonds, [])
        if isempty(interactions)
            return "<p style='color:#666;font-style:italic;'>No non-covalent interactions detected for this ligand.</p>"
        end

        res_map = Dict{String, Vector{Any}}()
        for d in interactions
            ch_disp = isempty(d.prot_chain) ? "_" : string(d.prot_chain)
            rk = "$(ch_disp) $(d.prot_resn) $(d.prot_resi)"
            push!(get!(res_map, rk, Any[]), d)
        end

        rows = ""
        sorted_keys = sort(collect(keys(res_map)), by=_residue_sort_key)
        for rk in sorted_keys
            items = res_map[rk]
            sort!(items, by = d -> (
                _natural_sort_key(hasproperty(d, :lig_unit_label) ? string(d.lig_unit_label) : ""),
                _interaction_priority(d.type),
                hasproperty(d, :distance) ? Float64(d.distance) : 0.0
            ))
            details_html = ""
            for d in items
                p_res_lbl = _html_escape("$(d.prot_resn) $(d.prot_resi)")
                p_atom = _html_escape(hasproperty(d, :prot_atom) ? string(d.prot_atom) : "")
                l_unit = _html_escape(hasproperty(d, :lig_unit_label) ? string(d.lig_unit_label) : string(cr[key][:ligand_resname]))
                l_atom = _html_escape(hasproperty(d, :lig_atom) ? string(d.lig_atom) : "")
                itype = _html_escape(string(d.type))
                hex_col = _interaction_hex_color(d.type)
                dist_str = hasproperty(d, :distance) ? @sprintf("%.2f", Float64(d.distance)) : "N/A"
                p_atom_part = isempty(p_atom) ? "" : " ($(p_atom))"
                l_atom_part = isempty(l_atom) ? "" : " ($(l_atom))"
                details_html *= "<div style='margin:2px 0;line-height:1.45;'>$(p_res_lbl)$(p_atom_part) &harr; <strong>$(l_unit)</strong>$(l_atom_part) &mdash; <span style='color:$(hex_col);font-weight:600;'>$(itype)</span>, $(dist_str) &Aring;</div>"
            end
            rk_esc = _html_escape(rk)
            rows *= "<tr><td style='border:1px solid #ddd;padding:6px;vertical-align:top;white-space:nowrap;font-weight:600;'>$(rk_esc)</td><td style='border:1px solid #ddd;padding:6px;vertical-align:top;'>$(details_html)</td></tr>"
        end

        return "<table style='width:100%;border-collapse:collapse;font-size:0.88em;'><thead><tr style='background:#f8f9fa;'><th style='border:1px solid #ddd;padding:6px;text-align:left;'>Protein Residue</th><th style='border:1px solid #ddd;padding:6px;text-align:left;'>Atom-Level Interactions (Protein &harr; Ligand Unit)</th></tr></thead><tbody>$(rows)</tbody></table>"
    end

    t1 = make_table(fk)
    t2 = make_table(sk)
    lbl1 = _html_escape(_get_display_label(cr[fk]))
    lbl2 = _html_escape(_get_display_label(cr[sk]))
    return """<div style="display:flex;gap:20px;flex-wrap:wrap;"><div style="flex:1;min-width:360px;"><h3 style="color:#007bff;border-bottom:2px solid #eee;padding-bottom:10px;">Complex 1 ($(lbl1))</h3>$(t1)</div><div style="flex:1;min-width:360px;"><h3 style="color:#007bff;border-bottom:2px solid #eee;padding-bottom:10px;">Complex 2 ($(lbl2))</h3>$(t2)</div></div>"""
end
