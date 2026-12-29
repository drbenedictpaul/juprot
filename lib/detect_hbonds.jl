# Filename: lib/detect_hbonds.jl

using PythonCall
using DataFrames

const _ELEMENT_SYMBOLS = Dict{Int, String}(
    1 => "H", 5 => "B", 6 => "C", 7 => "N", 8 => "O", 9 => "F",
    11 => "Na", 12 => "Mg", 15 => "P", 16 => "S", 17 => "Cl",
    19 => "K", 20 => "Ca", 25 => "Mn", 26 => "Fe", 27 => "Co",
    28 => "Ni", 29 => "Cu", 30 => "Zn", 35 => "Br", 53 => "I"
)

function _get_ob_atom_name(atom_obj)
    try
        ob_atom = PythonCall.pyhasattr(atom_obj, "OBAtom") ? atom_obj.OBAtom : atom_obj
        res = ob_atom.GetResidue()
        if res !== PythonCall.pybuiltins.None
            aname = String(strip(pyconvert(String, res.GetAtomID(ob_atom))))
            if !isempty(aname)
                return aname
            end
        end
        anum = pyconvert(Int, ob_atom.GetAtomicNum())
        idx = pyconvert(Int, ob_atom.GetIdx())
        sym = get(_ELEMENT_SYMBOLS, anum, "X")
        return "$(sym)$(idx)"
    catch
        return "ATOM"
    end
end

function _get_group_atom_label(group_obj, fallback::String="Group")
    try
        if PythonCall.pyhasattr(group_obj, "atoms") && group_obj.atoms !== PythonCall.pybuiltins.None
            names = String[]
            seen = Set{String}()
            for a in group_obj.atoms
                nm = _get_ob_atom_name(a)
                if !(nm in seen)
                    push!(seen, nm)
                    push!(names, nm)
                end
                if length(names) >= 3
                    break
                end
            end
            if !isempty(names)
                return join(names, "/")
            end
        end
    catch
    end
    return fallback
end

function _get_coords_tuple(coords_py)
    try
        return (
            pyconvert(Float64, coords_py[0]),
            pyconvert(Float64, coords_py[1]),
            pyconvert(Float64, coords_py[2])
        )
    catch
        return (0.0, 0.0, 0.0)
    end
end

function _euclidean3d(c1::Tuple{Float64, Float64, Float64}, c2::Tuple{Float64, Float64, Float64})
    dx = c1[1] - c2[1]
    dy = c1[2] - c2[2]
    dz = c1[3] - c2[3]
    return sqrt(dx*dx + dy*dy + dz*dz)
end

"""
Detect disjoint (non-fused), non-aromatic 5- or 6-membered oxygen-containing sugar rings
(4C+1O furanoses and 5C+1O pyranoses) from an OpenBabel OBMol via GetSSSR().
Returns a vector of NamedTuples (ring_num, atom_idxs, x, y) sorted deterministically
by lowest atom index in each ring.
"""
function detect_sugar_rings(obmol)
    rings_out = NamedTuple{(:ring_num, :atom_idxs, :x, :y), Tuple{Int, Vector{Int}, Float64, Float64}}[]
    try
        ob = pyimport("openbabel.openbabel")
        sssr = obmol.GetSSSR()
        if sssr === PythonCall.pybuiltins.None || pylen(sssr) == 0
            return rings_out
        end

        # Gather all atoms in the molecule once
        all_atoms = Dict{Int, Tuple{Int, Float64, Float64, Any}}()
        for a in ob.OBMolAtomIter(obmol)
            idx = pyconvert(Int, a.GetIdx())
            anum = pyconvert(Int, a.GetAtomicNum())
            ax = pyconvert(Float64, a.GetX())
            ay = pyconvert(Float64, a.GetY())
            all_atoms[idx] = (anum, ax, ay, a)
        end

        # Inspect every SSSR ring and track ring membership counts to exclude fused ring systems
        raw_rings = []
        atom_ring_count = Dict{Int, Int}()
        for r in sssr
            r_idxs = Int[]
            for (idx, (_, _, _, ob_a)) in all_atoms
                if pyconvert(Bool, r.IsMember(ob_a))
                    push!(r_idxs, idx)
                    atom_ring_count[idx] = get(atom_ring_count, idx, 0) + 1
                end
            end
            sort!(r_idxs)
            is_arom = pyconvert(Bool, r.IsAromatic())
            push!(raw_rings, (idxs=r_idxs, is_arom=is_arom))
        end

        # Filter strictly to disjoint, non-aromatic 4C+1O furanoses and 5C+1O pyranoses
        sugar_candidates = []
        for rr in raw_rings
            n = length(rr.idxs)
            if !(n == 5 || n == 6) || rr.is_arom
                continue
            end
            # Must be disjoint (non-fused): no atom shared with any other SSSR ring
            if any(get(atom_ring_count, idx, 0) != 1 for idx in rr.idxs)
                continue
            end
            c_count = count(idx -> all_atoms[idx][1] == 6, rr.idxs)
            o_count = count(idx -> all_atoms[idx][1] == 8, rr.idxs)
            if c_count == n - 1 && o_count == 1
                cx = sum(all_atoms[idx][2] for idx in rr.idxs) / n
                cy = sum(all_atoms[idx][3] for idx in rr.idxs) / n
                push!(sugar_candidates, (min_idx=first(rr.idxs), atom_idxs=rr.idxs, x=cx, y=cy))
            end
        end

        sort!(sugar_candidates, by = r -> r.min_idx)
        for (i, cand) in enumerate(sugar_candidates)
            push!(rings_out, (ring_num=i, atom_idxs=cand.atom_idxs, x=cand.x, y=cand.y))
        end
    catch e
        println("Warning in detect_sugar_rings: $e")
    end
    return rings_out
end

"""
Map every atom in `obmol` to its nearest sugar ring via multi-source BFS over OBAtom bonds,
and infer covalent inter-ring edges whenever bonded atoms belong to different rings.
"""
function _map_atoms_to_rings(obmol, rings_info)
    atom_to_ring = Dict{Int, Int}()
    ring_edges = Set{Tuple{Int, Int}}()
    try
        ob = pyimport("openbabel.openbabel")
        adj = Dict{Int, Vector{Int}}()
        bond_pairs = Tuple{Int, Int}[]

        for a in ob.OBMolAtomIter(obmol)
            adj[pyconvert(Int, a.GetIdx())] = Int[]
        end
        for b in ob.OBMolBondIter(obmol)
            u = pyconvert(Int, b.GetBeginAtomIdx())
            v = pyconvert(Int, b.GetEndAtomIdx())
            push!(get!(adj, u, Int[]), v)
            push!(get!(adj, v, Int[]), u)
            push!(bond_pairs, (u, v))
        end
        for (_, nbrs) in adj
            sort!(nbrs)
        end

        # Multi-source BFS seeded deterministically in Ring 1..K order
        queue = Int[]
        for r in rings_info
            for idx in r.atom_idxs
                atom_to_ring[idx] = r.ring_num
                push!(queue, idx)
            end
        end

        head = 1
        while head <= length(queue)
            curr = queue[head]
            head += 1
            curr_ring = atom_to_ring[curr]
            for nbr in get(adj, curr, Int[])
                if !haskey(atom_to_ring, nbr)
                    atom_to_ring[nbr] = curr_ring
                    push!(queue, nbr)
                end
            end
        end

        # Fallback for any disconnected atoms: assign by nearest ring centroid
        for a in ob.OBMolAtomIter(obmol)
            idx = pyconvert(Int, a.GetIdx())
            if !haskey(atom_to_ring, idx)
                ax = pyconvert(Float64, a.GetX())
                ay = pyconvert(Float64, a.GetY())
                best_r = rings_info[1].ring_num
                best_d = Inf
                for r in rings_info
                    d = (ax - r.x)^2 + (ay - r.y)^2
                    if d < best_d
                        best_d = d
                        best_r = r.ring_num
                    end
                end
                atom_to_ring[idx] = best_r
            end
        end

        # Infer covalent inter-ring branching edges
        for (u, v) in bond_pairs
            ru = get(atom_to_ring, u, 0)
            rv = get(atom_to_ring, v, 0)
            if ru != 0 && rv != 0 && ru != rv
                push!(ring_edges, (min(ru, rv), max(ru, rv)))
            end
        end
    catch e
        println("Warning in _map_atoms_to_rings: $e")
    end
    return atom_to_ring, sort!(collect(ring_edges))
end

function _format_composite_sequence(members::Vector{Tuple{String, String, Int}})
    names = [m[1] for m in members]
    if length(names) <= 10
        return join(names, "-")
    else
        return join(names[1:8], "-") * "-..."
    end
end

function _is_composite_ligand(lig_obj, members::Vector{Tuple{String, String, Int}})
    if length(members) > 1
        return true
    end
    if PythonCall.pyhasattr(lig_obj, "composite")
        comp = lig_obj.composite
        if comp !== PythonCall.pybuiltins.None && pyconvert(Bool, comp)
            return true
        end
    end
    return false
end

function _extract_members(lig_obj)
    members = Tuple{String, String, Int}[]
    if PythonCall.pyhasattr(lig_obj, "members") && lig_obj.members !== PythonCall.pybuiltins.None
        for m in lig_obj.members
            push!(members, (pyconvert(String, m[0]), strip(pyconvert(String, m[1])), pyconvert(Int, m[2])))
        end
    end
    if isempty(members)
        hetid = PythonCall.pyhasattr(lig_obj, "hetid") ? strip(pyconvert(String, lig_obj.hetid)) : "LIG"
        chain = PythonCall.pyhasattr(lig_obj, "chain") ? strip(pyconvert(String, lig_obj.chain)) : ""
        pos = PythonCall.pyhasattr(lig_obj, "position") ? pyconvert(Int, lig_obj.position) : 0
        push!(members, (hetid, chain, pos))
    end
    return members
end

function detect_hbonds(pdb_file::String, ligand_selector::String)
    interactions_found = NamedTuple[]
    ligand_meta = Dict{String, Any}(
        "chain" => "",
        "resi" => 0,
        "hetid" => ligand_selector,
        "site_key" => ligand_selector,
        "display_label" => ligand_selector,
        "short_label" => ligand_selector,
        "is_multi_unit" => false,
        "units" => NamedTuple{(:label, :short_label, :x, :y), Tuple{String, String, Float64, Float64}}[],
        "edges" => Tuple{String, String}[]
    )

    try
        plip_prep = pyimport("plip.structure.preparation")
        ob = pyimport("openbabel.openbabel")

        mol = plip_prep.PDBComplex()
        mol.load_pdb(pdb_file)
        mol.analyze()

        binding_sites = mol.interaction_sets
        if binding_sites === PythonCall.pybuiltins.None || pylen(binding_sites) == 0
            return (interactions_found, ligand_meta)
        end

        all_sites = Tuple{String, Any}[]
        for (site_key_py, site) in pyconvert(Dict, binding_sites)
            if PythonCall.pyhasattr(site, "ligand") && site.ligand !== PythonCall.pybuiltins.None
                push!(all_sites, (pyconvert(String, site_key_py), site))
            end
        end

        # Deterministic sort by (chain, position, site_key)
        sort!(all_sites, by = pair -> begin
            s = pair[2]
            ch = PythonCall.pyhasattr(s.ligand, "chain") ? strip(pyconvert(String, s.ligand.chain)) : ""
            pos = PythonCall.pyhasattr(s.ligand, "position") ? pyconvert(Int, s.ligand.position) : 0
            (ch, pos, pair[1])
        end)

        # Match requested site(s)
        matched_sites = Tuple{String, Any}[]
        is_all_mode = startswith(ligand_selector, "ALL:")
        if is_all_mode
            target_hetid = strip(ligand_selector[5:end])
            for (sk, site) in all_sites
                hetid = strip(pyconvert(String, site.ligand.hetid))
                if hetid == target_hetid
                    push!(matched_sites, (sk, site))
                end
            end
        else
            # 1. Exact PLIP site_key match (e.g., "MAN:B:1", "ASD:A:601")
            for (sk, site) in all_sites
                if sk == ligand_selector
                    push!(matched_sites, (sk, site))
                    break
                end
            end
            # 2. Backwards-compatible fallback: match plain 3-letter HETID (e.g., "ASD", "MAN")
            if isempty(matched_sites)
                for (sk, site) in all_sites
                    hetid = strip(pyconvert(String, site.ligand.hetid))
                    if hetid == ligand_selector
                        push!(matched_sites, (sk, site))
                        break
                    end
                end
            end
        end

        if isempty(matched_sites)
            return (interactions_found, ligand_meta)
        end

        # Determine whether subunit labels need chain prefixes to avoid collisions across chains
        distinct_chains = Set{String}()
        for (_, site) in matched_sites
            for m in _extract_members(site.ligand)
                push!(distinct_chains, isempty(m[2]) ? "_" : m[2])
            end
        end
        use_chain_prefix = (is_all_mode && length(matched_sites) > 1) || length(distinct_chains) > 1

        all_units = NamedTuple{(:label, :short_label, :x, :y), Tuple{String, String, Float64, Float64}}[]
        seen_unit_labels = Set{String}()
        all_edges = Tuple{String, String}[]
        seen_edges = Set{Tuple{String, String}}()

        first_lig = matched_sites[1][2].ligand
        first_hetid = strip(pyconvert(String, first_lig.hetid))
        first_chain = PythonCall.pyhasattr(first_lig, "chain") ? strip(pyconvert(String, first_lig.chain)) : ""
        first_pos = PythonCall.pyhasattr(first_lig, "position") ? pyconvert(Int, first_lig.position) : 0
        first_members = _extract_members(first_lig)
        first_sugar_ring_count = 0

        for (site_key, site) in matched_sites
            lig = site.ligand
            lig_hetid = strip(pyconvert(String, lig.hetid))
            lig_chain_site = PythonCall.pyhasattr(lig, "chain") ? strip(pyconvert(String, lig.chain)) : ""
            lig_pos_site = PythonCall.pyhasattr(lig, "position") ? pyconvert(Int, lig.position) : 0
            members = _extract_members(lig)
            is_comp = _is_composite_ligand(lig, members)

            pymol = PythonCall.pyhasattr(lig, "molecule") ? lig.molecule :
                    (PythonCall.pyhasattr(lig, "mol") ? lig.mol : PythonCall.pybuiltins.None)
            obmol = pymol !== PythonCall.pybuiltins.None ? pymol.OBMol : PythonCall.pybuiltins.None

            # Ring fallback state for merged single-residue glycans
            use_ring_fallback = false
            rings_info = NamedTuple{(:ring_num, :atom_idxs, :x, :y), Tuple{Int, Vector{Int}, Float64, Float64}}[]
            atom_to_ring = Dict{Int, Int}()
            ring_num_to_label = Dict{Int, String}()

            if is_comp && obmol !== PythonCall.pybuiltins.None
                # Native multi-residue composite glycan: compute per-subunit centroids & covalent edges
                sub_coords = Dict{Tuple{String, String, Int}, Vector{Tuple{Float64, Float64}}}()
                for a in ob.OBMolAtomIter(obmol)
                    if pyconvert(Int, a.GetAtomicNum()) == 1
                        continue
                    end
                    res = a.GetResidue()
                    if res !== PythonCall.pybuiltins.None
                        rk = (strip(pyconvert(String, res.GetName())), strip(pyconvert(String, res.GetChain())), pyconvert(Int, res.GetNum()))
                        push!(get!(sub_coords, rk, Tuple{Float64, Float64}[]), (pyconvert(Float64, a.GetX()), pyconvert(Float64, a.GetY())))
                    end
                end

                sub_key_to_label = Dict{Tuple{String, String, Int}, String}()
                ordered_members = sort(unique(members), by = m -> (m[2], m[3], m[1]))
                for m in ordered_members
                    (m_resn, m_ch, m_pos) = m
                    ch_disp = isempty(m_ch) ? "_" : m_ch
                    u_label = use_chain_prefix ? "$(m_resn) $(ch_disp):$(m_pos)" : "$(m_resn) $(m_pos)"
                    s_label = use_chain_prefix ? "$(ch_disp):$(m_resn)$(m_pos)" : "$(m_resn) $(m_pos)"
                    sub_key_to_label[m] = u_label
                    pts = get(sub_coords, m, Tuple{Float64, Float64}[])
                    if !isempty(pts) && !(u_label in seen_unit_labels)
                        cx = sum(p[1] for p in pts) / length(pts)
                        cy = sum(p[2] for p in pts) / length(pts)
                        push!(all_units, (label=u_label, short_label=s_label, x=cx, y=cy))
                        push!(seen_unit_labels, u_label)
                    end
                end

                # Inter-subunit covalent bonds directly from OBMol
                for b in ob.OBMolBondIter(obmol)
                    r1 = b.GetBeginAtom().GetResidue()
                    r2 = b.GetEndAtom().GetResidue()
                    if r1 !== PythonCall.pybuiltins.None && r2 !== PythonCall.pybuiltins.None
                        k1 = (strip(pyconvert(String, r1.GetName())), strip(pyconvert(String, r1.GetChain())), pyconvert(Int, r1.GetNum()))
                        k2 = (strip(pyconvert(String, r2.GetName())), strip(pyconvert(String, r2.GetChain())), pyconvert(Int, r2.GetNum()))
                        if k1 != k2 && haskey(sub_key_to_label, k1) && haskey(sub_key_to_label, k2)
                            l1, l2 = sub_key_to_label[k1], sub_key_to_label[k2]
                            ek = l1 < l2 ? (l1, l2) : (l2, l1)
                            if !(ek in seen_edges)
                                push!(seen_edges, ek)
                                push!(all_edges, ek)
                            end
                        end
                    end
                end
            else
                # Single-residue site: check OpenBabel sugar-ring fallback for merged docked glycans
                if obmol !== PythonCall.pybuiltins.None && length(members) == 1
                    rings_info = detect_sugar_rings(obmol)
                    if length(rings_info) >= 2
                        use_ring_fallback = true
                        if site_key == matched_sites[1][1]
                            first_sugar_ring_count = length(rings_info)
                        end
                        atom_to_ring, ring_edges = _map_atoms_to_rings(obmol, rings_info)
                        ch_disp = isempty(lig_chain_site) ? "_" : lig_chain_site
                        base_unit = use_chain_prefix ? "$(lig_hetid) $(ch_disp):$(lig_pos_site)" : "$(lig_hetid) $(lig_pos_site)"
                        for r in rings_info
                            u_label = "$(base_unit) [Ring $(r.ring_num)]"
                            s_label = use_chain_prefix ? "$(ch_disp):Ring $(r.ring_num)" : "Ring $(r.ring_num)"
                            ring_num_to_label[r.ring_num] = u_label
                            if !(u_label in seen_unit_labels)
                                push!(all_units, (label=u_label, short_label=s_label, x=r.x, y=r.y))
                                push!(seen_unit_labels, u_label)
                            end
                        end
                        for (r1, r2) in ring_edges
                            if haskey(ring_num_to_label, r1) && haskey(ring_num_to_label, r2)
                                l1, l2 = ring_num_to_label[r1], ring_num_to_label[r2]
                                ek = l1 < l2 ? (l1, l2) : (l2, l1)
                                if !(ek in seen_edges)
                                    push!(seen_edges, ek)
                                    push!(all_edges, ek)
                                end
                            end
                        end
                    end
                end

                # Standard single-unit site centroid
                if !use_ring_fallback
                    ch_disp = isempty(lig_chain_site) ? "_" : lig_chain_site
                    u_label = use_chain_prefix ? "$(lig_hetid) $(ch_disp):$(lig_pos_site)" : "$(lig_hetid) $(lig_pos_site)"
                    s_label = use_chain_prefix ? "$(lig_hetid) $(ch_disp):$(lig_pos_site)" : "$(lig_hetid) $(lig_pos_site)"
                    cx, cy = 0.0, 0.0
                    if PythonCall.pyhasattr(lig, "centroid") && lig.centroid !== PythonCall.pybuiltins.None
                        c3 = _get_coords_tuple(lig.centroid)
                        cx, cy = c3[1], c3[2]
                    elseif obmol !== PythonCall.pybuiltins.None
                        pts = Tuple{Float64, Float64}[]
                        for a in ob.OBMolAtomIter(obmol)
                            if pyconvert(Int, a.GetAtomicNum()) != 1
                                push!(pts, (pyconvert(Float64, a.GetX()), pyconvert(Float64, a.GetY())))
                            end
                        end
                        if !isempty(pts)
                            cx = sum(p[1] for p in pts) / length(pts)
                            cy = sum(p[2] for p in pts) / length(pts)
                        end
                    end
                    if !(u_label in seen_unit_labels)
                        push!(all_units, (label=u_label, short_label=s_label, x=cx, y=cy))
                        push!(seen_unit_labels, u_label)
                    end
                end
            end

            # Helper to resolve lig_unit_label for any interaction in this site
            function resolve_unit_label(l_resn::AbstractString, l_ch::AbstractString, l_resi::Int, lig_atom_idx::Int, l_coords::Tuple{Float64, Float64, Float64})
                if use_ring_fallback
                    rnum = get(atom_to_ring, lig_atom_idx, 0)
                    if rnum == 0 && !isempty(rings_info)
                        # Fallback to nearest ring centroid by X/Y coordinates
                        best_r = rings_info[1].ring_num
                        best_d = Inf
                        for r in rings_info
                            d = (l_coords[1] - r.x)^2 + (l_coords[2] - r.y)^2
                            if d < best_d
                                best_d = d
                                best_r = r.ring_num
                            end
                        end
                        rnum = best_r
                    end
                    if haskey(ring_num_to_label, rnum)
                        return ring_num_to_label[rnum]
                    end
                end
                ch_disp = isempty(l_ch) ? "_" : l_ch
                return use_chain_prefix ? "$(l_resn) $(ch_disp):$(l_resi)" : "$(l_resn) $(l_resi)"
            end

            function push_interaction!(item, type_label::AbstractString, p_atom::AbstractString, p_coords::Tuple{Float64, Float64, Float64},
                                       l_atom::AbstractString, l_coords::Tuple{Float64, Float64, Float64}, lig_atom_idx::Int, dist_val::Float64)
                p_resn = String(strip(pyconvert(String, item.restype)))
                p_resi = pyconvert(Int, item.resnr)
                p_chain = PythonCall.pyhasattr(item, "reschain") ? String(strip(pyconvert(String, item.reschain))) : ""

                l_resn = PythonCall.pyhasattr(item, "restype_l") ? String(strip(pyconvert(String, item.restype_l))) : String(lig_hetid)
                l_resi = PythonCall.pyhasattr(item, "resnr_l") ? pyconvert(Int, item.resnr_l) : lig_pos_site
                l_chain = PythonCall.pyhasattr(item, "reschain_l") ? String(strip(pyconvert(String, item.reschain_l))) : String(lig_chain_site)

                u_label = resolve_unit_label(l_resn, l_chain, l_resi, lig_atom_idx, l_coords)

                push!(interactions_found, (
                    prot_resn = p_resn,
                    prot_resi = p_resi,
                    prot_chain = p_chain,
                    prot_atom = String(p_atom),
                    prot_coords = p_coords,
                    lig_resn = l_resn,
                    lig_resi = l_resi,
                    lig_chain = l_chain,
                    lig_unit_label = String(u_label),
                    lig_atom = String(l_atom),
                    lig_coords = l_coords,
                    type = String(type_label),
                    distance = round(dist_val, digits=2)
                ))
            end

            # 1. Hydrogen Bonds (protein donor & ligand donor)
            for attr in ("hbonds_pdon", "hbonds_ldon")
                if PythonCall.pyhasattr(site, attr)
                    lst = getproperty(site, Symbol(attr))
                    if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                        for item in lst
                            prot_is_don = pyconvert(Bool, item.protisdon)
                            p_obj = prot_is_don ? item.d : item.a
                            l_obj = prot_is_don ? item.a : item.d
                            p_atom = _get_ob_atom_name(p_obj)
                            l_atom = _get_ob_atom_name(l_obj)
                            p_coords = _get_coords_tuple(p_obj.coords)
                            l_coords = _get_coords_tuple(l_obj.coords)
                            l_idx = pyconvert(Int, l_obj.idx)
                            dist_val = PythonCall.pyhasattr(item, "distance_ad") ? pyconvert(Float64, item.distance_ad) : _euclidean3d(p_coords, l_coords)
                            push_interaction!(item, "Hydrogen Bond", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                        end
                    end
                end
            end

            # 2. Hydrophobic Contacts
            if PythonCall.pyhasattr(site, "hydrophobic_contacts")
                lst = site.hydrophobic_contacts
                if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                    for item in lst
                        p_obj = item.bsatom
                        l_obj = item.ligatom
                        p_atom = _get_ob_atom_name(p_obj)
                        l_atom = _get_ob_atom_name(l_obj)
                        p_coords = _get_coords_tuple(p_obj.coords)
                        l_coords = _get_coords_tuple(l_obj.coords)
                        l_idx = pyconvert(Int, l_obj.idx)
                        dist_val = pyconvert(Float64, item.distance)
                        push_interaction!(item, "Hydrophobic", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                    end
                end
            end

            # 3. Salt Bridges
            for attr in ("saltbridge_lneg", "saltbridge_pneg")
                if PythonCall.pyhasattr(site, attr)
                    lst = getproperty(site, Symbol(attr))
                    if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                        for item in lst
                            prot_is_pos = pyconvert(Bool, item.protispos)
                            p_grp = prot_is_pos ? item.positive : item.negative
                            l_grp = prot_is_pos ? item.negative : item.positive
                            p_atom = _get_group_atom_label(p_grp, "Charged")
                            l_atom = _get_group_atom_label(l_grp, "Charged")
                            p_coords = _get_coords_tuple(p_grp.center)
                            l_coords = _get_coords_tuple(l_grp.center)
                            l_idx = (PythonCall.pyhasattr(l_grp, "atoms") && pylen(l_grp.atoms) > 0) ? pyconvert(Int, l_grp.atoms[0].idx) : 0
                            dist_val = pyconvert(Float64, item.distance)
                            push_interaction!(item, "Salt Bridge", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                        end
                    end
                end
            end

            # 4. Pi-Stacking
            if PythonCall.pyhasattr(site, "pistacking")
                lst = site.pistacking
                if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                    for item in lst
                        p_grp = item.proteinring
                        l_grp = item.ligandring
                        p_coords = _get_coords_tuple(p_grp.center)
                        l_coords = _get_coords_tuple(l_grp.center)
                        l_idx = (PythonCall.pyhasattr(l_grp, "atoms") && pylen(l_grp.atoms) > 0) ? pyconvert(Int, l_grp.atoms[0].idx) : 0
                        dist_val = pyconvert(Float64, item.distance)
                        push_interaction!(item, "Pi-Stacking", "Ring", p_coords, "Ring", l_coords, l_idx, dist_val)
                    end
                end
            end

            # 5. Pi-Cation
            for attr in ("pication_laro", "pication_paro")
                if PythonCall.pyhasattr(site, attr)
                    lst = getproperty(site, Symbol(attr))
                    if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                        for item in lst
                            prot_charged = pyconvert(Bool, item.protcharged)
                            p_grp = prot_charged ? item.charge : item.ring
                            l_grp = prot_charged ? item.ring : item.charge
                            p_atom = prot_charged ? _get_group_atom_label(p_grp, "Cation") : "Ring"
                            l_atom = prot_charged ? "Ring" : _get_group_atom_label(l_grp, "Cation")
                            p_coords = _get_coords_tuple(p_grp.center)
                            l_coords = _get_coords_tuple(l_grp.center)
                            l_idx = (PythonCall.pyhasattr(l_grp, "atoms") && pylen(l_grp.atoms) > 0) ? pyconvert(Int, l_grp.atoms[0].idx) : 0
                            dist_val = pyconvert(Float64, item.distance)
                            push_interaction!(item, "Pi-Cation", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                        end
                    end
                end
            end

            # 6. Halogen Bonds
            if PythonCall.pyhasattr(site, "halogen_bonds")
                lst = site.halogen_bonds
                if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                    for item in lst
                        p_obj = item.acc.o
                        l_obj = item.don.x
                        p_atom = _get_ob_atom_name(p_obj)
                        l_atom = _get_ob_atom_name(l_obj)
                        p_coords = _get_coords_tuple(p_obj.coords)
                        l_coords = _get_coords_tuple(l_obj.coords)
                        l_idx = pyconvert(Int, l_obj.idx)
                        dist_val = pyconvert(Float64, item.distance)
                        push_interaction!(item, "Halogen Bond", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                    end
                end
            end

            # 7. Water Bridges
            if PythonCall.pyhasattr(site, "water_bridges")
                lst = site.water_bridges
                if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                    for item in lst
                        prot_is_don = pyconvert(Bool, item.protisdon)
                        p_obj = prot_is_don ? item.d : item.a
                        l_obj = prot_is_don ? item.a : item.d
                        p_atom = _get_ob_atom_name(p_obj)
                        l_atom = _get_ob_atom_name(l_obj)
                        p_coords = _get_coords_tuple(p_obj.coords)
                        l_coords = _get_coords_tuple(l_obj.coords)
                        l_idx = pyconvert(Int, l_obj.idx)
                        dist_val = _euclidean3d(p_coords, l_coords)
                        push_interaction!(item, "Water Bridge", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                    end
                end
            end

            # 8. Metal Complexes (strictly protein-coordinating entries only)
            if PythonCall.pyhasattr(site, "metal_complexes")
                lst = site.metal_complexes
                if lst !== PythonCall.pybuiltins.None && pylen(lst) > 0
                    for item in lst
                        loc = PythonCall.pyhasattr(item, "location") ? lowercase(strip(pyconvert(String, item.location))) : ""
                        if !startswith(loc, "protein")
                            continue
                        end
                        p_obj = item.target.atom
                        l_obj = item.metal
                        p_atom = _get_ob_atom_name(p_obj)
                        l_atom = _get_ob_atom_name(l_obj)
                        p_coords = _get_coords_tuple(p_obj.coords)
                        l_coords = _get_coords_tuple(l_obj.coords)
                        l_idx = pyconvert(Int, l_obj.idx)
                        dist_val = pyconvert(Float64, item.distance)
                        push_interaction!(item, "Metal Complex", p_atom, p_coords, l_atom, l_coords, l_idx, dist_val)
                    end
                end
            end
        end

        # Build human-readable display labels
        display_label = ligand_selector
        short_label = ligand_selector
        if is_all_mode
            display_label = "ALL $(first_hetid) sites ($(length(matched_sites)) sites)"
            short_label = "ALL $(first_hetid) ($(length(matched_sites)) sites)"
        elseif _is_composite_ligand(first_lig, first_members)
            seq = _format_composite_sequence(first_members)
            ch_str = isempty(first_chain) ? "_" : first_chain
            display_label = "Composite Glycan: $(seq) ($(length(first_members)) units, Chain $(ch_str))"
            short_label = "$(first_hetid) Glycan ($(length(first_members)) units, Chain $(ch_str))"
        elseif first_sugar_ring_count >= 2
            ch_str = isempty(first_chain) ? "_" : first_chain
            display_label = "$(first_hetid) (Chain $(ch_str), Pos $(first_pos) — $(first_sugar_ring_count) sugar rings)"
            short_label = "$(first_hetid) $(first_pos) ($(first_sugar_ring_count) rings)"
        else
            ch_str = isempty(first_chain) ? "_" : first_chain
            display_label = "$(first_hetid) (Chain $(ch_str), Pos $(first_pos))"
            short_label = "$(first_hetid) $(ch_str):$(first_pos)"
        end

        ligand_meta = Dict{String, Any}(
            "chain" => first_chain,
            "resi" => first_pos,
            "hetid" => first_hetid,
            "site_key" => ligand_selector,
            "display_label" => display_label,
            "short_label" => short_label,
            "is_multi_unit" => length(all_units) > 1,
            "units" => all_units,
            "edges" => all_edges
        )
    catch e
        println("ERROR in interaction detection: ")
        Base.showerror(stdout, e)
        println()
    end

    return (interactions_found, ligand_meta)
end
