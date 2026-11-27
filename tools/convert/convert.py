"""convert.py: convert dislocation network files between formats

Supported formats (detected from the file extension or set with --from/--to):
    data   ParaDiS/OpenDiS data file (.data)          read / write
    h5     OpenDiS HDF5 file (.h5, .hdf5)             read / write
    json   OpenDiS JSON file (.json)                  read / write
    ca     Crystal Analysis file (.ca)                read / write
    vtk    VTK file (.vtk)                            write only

Units and Burgers vector conventions:
    In data/h5/json files, lengths are in units of the Burgers vector
    magnitude and Burgers vectors are expressed in the lab frame, normalized
    so that the native Burgers vector has unit magnitude (1/2<111> in bcc,
    1/2<110> in fcc).
    In ca files, Burgers vectors are expressed in the crystal frame in
    lattice units (e.g. 0.5 0.5 0.5 for 1/2[111]), and the cluster
    orientation matrix O maps crystal to lab frame: b_lab = O.b_crystal.
    In ca files written by DXA, O also includes the lattice parameter a,
    lengths are in physical units (e.g. Angstrom), and the Burgers vector
    magnitude is burgmag = |b_native|*a (e.g. sqrt(3)/2*a in bcc). Lengths
    are then rescaled by 1/burgmag on reading. This can be overridden with
    --scale (lengths in the ca file = scale * lengths in other formats).

Reading ca files performs the following:
    - rescale the lengths to Burgers units by extracting the lattice
      parameter from the orientation O matrix
    - line end points paired in the DISLOCATION_JUNCTIONS rings, and the end
      points of closed lines, are merged into the same node
    - double links (several segments connecting the same two nodes) are
      merged by summing their Burgers vectors (merge_double_links)
    - end nodes and nodes that do not conserve the Burgers vector are
      pinned (constraint 7)
    - glide planes are not stored in ca files: plane normals are computed
      as (b x t), and snapped to the closest {110} (bcc) or {111} (fcc)
      plane if within 0.99 (always with --enforce-planes). Screw segments
      take the plane of the closest non-screw segment of the line.

Writing a ca file requires the crystal structure (and optionally its
orientation), which are taken from the input file if it is a ca file, or
must otherwise be given with --crystal (and --rorient). By default, the
conversion to ca files preserves the original lengths. To rescale the
system to physical units (e.g. Angstrom), use option --scale.

Optional processing (any input format):
    --remesh SEGSIZE  remesh lines to the given average segment length
                      (in Burgers units, e.g. 5.0)
    --paradis-box     shift the box so that it is centered on the origin
                      and rescale it to even integer sizes, as required by
                      ParaDiS (orthorhombic cells only)

Usage examples:
    python convert.py config.data config.h5
    python convert.py config.ca config.data
    python convert.py loop.ca loop.data --remesh 5 --paradis-box
    python convert.py config.json config.ca --crystal bcc
    python convert.py config.data config.ca --crystal fcc --rorient 1 1 0 -1 1 0 0 0 1

Nicolas Bertin
bertin1@llnl.gov
"""

import os, sys, json, argparse
import numpy as np

# Import pyexadis
script_dir = os.path.dirname(os.path.abspath(__file__))
pyexadis_path = os.path.join(script_dir, '../../python/')
if not pyexadis_path in sys.path: sys.path.append(pyexadis_path)
if not script_dir in sys.path: sys.path.append(script_dir)
try:
    import pyexadis
    from pyexadis_base import ExaDisNet, NodeConstraints
except ImportError:
    raise ImportError('Cannot import pyexadis')

# Import OpenDiS framework
opendis_path = os.path.join(script_dir, '../../../../python/')
if not opendis_path in sys.path: sys.path.append(opendis_path)
try:
    # Try importing DisNetManager from OpenDiS
    from framework.disnet_manager import DisNetManager
except ImportError:
    # Use dummy DisNetManager if OpenDiS is not available
    from pyexadis_base import DisNetManager


FORMATS = {
    'data': ['.data'],
    'h5':   ['.h5', '.hdf5'],
    'json': ['.json'],
    'ca':   ['.ca'],
    'vtk':  ['.vtk'],
}
READ_FORMATS = ['data', 'h5', 'json', 'ca']
WRITE_FORMATS = ['data', 'h5', 'json', 'ca', 'vtk']

# Magnitude of the native Burgers vector in lattice units
NATIVE_BURGMAG = {'bcc': np.sqrt(3.0)/2.0, 'fcc': np.sqrt(2.0)/2.0}


def detect_format(filename, fmt=None):
    if fmt is not None:
        fmt = fmt.lower()
        if fmt in ['paradis']: fmt = 'data'
        if fmt in ['hdf5']: fmt = 'h5'
        if not fmt in FORMATS:
            raise ValueError(f"Unknown format '{fmt}'")
        return fmt
    ext = os.path.splitext(filename)[1].lower()
    for f, exts in FORMATS.items():
        if ext in exts: return f
    raise ValueError(f"Cannot detect format of file '{filename}', use --from/--to")


def normalize_rotation(R):
    """Return the rotation matrix with normalized rows"""
    R = np.asarray(R, dtype=float).reshape(3,3)
    R = R / np.linalg.norm(R, axis=1)[:,None]
    if np.abs(np.abs(np.linalg.det(R))-1.0) > 1e-3:
        raise ValueError(f"Orientation matrix is not orthogonal:\n{R}")
    return R


# ---------------------------------------------------------------------------
#  Glide planes reconstruction
# ---------------------------------------------------------------------------

def plane_family(crystal):
    """Normalized plane normals of the glide plane family (crystal frame)"""
    if crystal == 'bcc':
        p = np.array([[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]], dtype=float)
    elif crystal == 'fcc':
        p = np.array([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]], dtype=float)
    else:
        raise ValueError(f"Unsupported crystal '{crystal}'")
    return p / np.linalg.norm(p, axis=1)[:,None]


def any_normal(b):
    """Return an arbitrary unit vector normal to b"""
    a = np.eye(3)[np.argmin(np.abs(b))]
    n = np.cross(b, a)
    return n / np.linalg.norm(n)


def link_glide_planes(b, dirs, crystal, R, enforce=False):
    """Glide planes of the segments of a line with lab Burgers vector b
    and segment line vectors dirs (lab frame).

    As in DNA export_paradis, the plane of a non-screw segment is (b x t).
    As in ExaDiS find_precise_glide_plane, it is snapped to the closest
    crystallographic plane containing b if within 0.99 (always if enforce).
    Screw segments take the plane of the closest non-screw segment of the
    line, or, for fully screw lines, the crystallographic plane that best
    contains the line.
    """
    nseg = dirs.shape[0]
    bn = b / np.linalg.norm(b)
    ln = dirs / np.maximum(np.linalg.norm(dirs, axis=1), 1e-20)[:,None]
    nrm = np.cross(bn, ln)
    nn = np.linalg.norm(nrm, axis=1)
    screw = (nn < 0.1) | (np.abs(ln @ bn) > 0.995)
    planes = np.zeros((nseg, 3))
    planes[~screw] = nrm[~screw] / nn[~screw][:,None]

    # Candidate crystallographic planes (lab frame) containing b
    cand = np.zeros((0,3))
    if crystal is not None:
        cand = plane_family(crystal) @ R.T
        cand = cand[np.abs(cand @ bn) < 1e-3]

    if cand.shape[0] > 0 and np.any(~screw):
        s = np.abs(planes[~screw] @ cand.T)
        snap = enforce | (s.max(axis=1) > 0.99)
        ind = np.where(~screw)[0][snap]
        planes[ind] = cand[np.argmax(s[snap], axis=1)]

    if np.any(~screw):
        ind = np.where(~screw)[0]
        for k in np.where(screw)[0]:
            planes[k] = planes[ind[np.argmin(np.abs(ind-k))]]
    elif cand.shape[0] > 0:
        planes[:] = cand[np.argmin(np.abs(ln @ cand.T).sum(axis=0))]
    else:
        planes[:] = any_normal(bn)
    return planes


# ---------------------------------------------------------------------------
#  Readers
# ---------------------------------------------------------------------------

def read_json(filename):
    N = DisNetManager(ExaDisNet())
    try:
        N.read_json(filename)
    except:
        raise TypeError(f"Cannot use read_json() with pyexadis_base.DisNetManager\n" \
                        f"Make sure OpenDiS framework.disnet_manager is in your path")
    return N


def parse_ca(filename):
    """Parse a ca file into a dict of raw data"""
    with open(filename, 'r') as f:
        lines = [l.strip() for l in f]
    nlines = len(lines)

    ca = {
        'structures': {},  # structure id -> name
        'clusters': {},    # cluster id -> [structure id, orientation]
        'origin': np.zeros(3),
        'H': np.eye(3),
        'pbc': [1, 1, 1],
        'dislocs': [],     # (burgers crystal, cluster id, points)
        'junctions': None,
    }
    i = 0
    cur_struct = None
    cur_cluster = None
    while i < nlines:
        tok = lines[i].split()
        if len(tok) == 0:
            i += 1; continue
        key = tok[0]
        if key == 'STRUCTURE_TYPE':
            cur_struct = int(tok[1])
        elif key == 'NAME' and cur_struct is not None:
            ca['structures'][cur_struct] = tok[1].lower()
        elif key == 'END_STRUCTURE_TYPE':
            cur_struct = None
        elif key == 'SIMULATION_CELL_ORIGIN':
            ca['origin'] = np.array(tok[1:4], dtype=float)
        elif key == 'SIMULATION_CELL_MATRIX':
            # Rows of the cell matrix H, whose columns are the cell vectors
            ca['H'] = np.array([lines[i+k].split()[:3] for k in range(1,4)], dtype=float)
            i += 3
        elif key == 'PBC_FLAGS':
            ca['pbc'] = [int(p) for p in tok[1:4]]
        elif key == 'CLUSTER':
            cur_cluster = int(tok[1])
            ca['clusters'][cur_cluster] = [None, np.eye(3)]
        elif key == 'CLUSTER_STRUCTURE':
            ca['clusters'][cur_cluster][0] = int(tok[1])
        elif key == 'CLUSTER_ORIENTATION':
            ca['clusters'][cur_cluster][1] = np.array([lines[i+k].split()[:3] for k in range(1,4)], dtype=float)
            i += 3
        elif key == 'END_CLUSTER':
            cur_cluster = None
        elif key == 'DISLOCATIONS':
            ndisloc = int(tok[1])
            i += 1
            for d in range(ndisloc):
                # id, burgers vector, cluster id, number of points, points
                b = np.array(lines[i+1].split()[:3], dtype=float)
                cid = int(lines[i+2].split()[0])
                npts = int(lines[i+3].split()[0])
                pts = np.array([lines[i+4+k].split()[:3] for k in range(npts)], dtype=float)
                ca['dislocs'].append((b, cid, pts))
                i += 4 + npts
            continue
        elif key == 'DISLOCATION_JUNCTIONS':
            nd = len(ca['dislocs'])
            ca['junctions'] = [tuple(int(v) for v in lines[i+1+k].split()[:2]) for k in range(2*nd)]
            i += 1 + 2*nd
            continue
        i += 1
    return ca


def read_ca(filename, scale=None, enforce_planes=False, flip_burgers=False, tol=1e-2):
    """Read a Crystal Analysis (.ca) file.

    Lengths are divided by scale (default: burgmag = |b_native|*a if the
    cluster orientation includes the lattice parameter a, as in DXA files,
    1 otherwise). Burgers vectors are converted from the crystal frame
    (lattice units) to the lab frame, normalized by the native Burgers
    vector magnitude. Returns (N, crystal, Rorient, scale).
    """
    ca = parse_ca(filename)
    if len(ca['clusters']) == 0:
        raise ValueError(f"No cluster found in ca file '{filename}'")

    # Crystal structure and orientation of each cluster
    cluster_info = {}
    for cid, (sid, O) in ca['clusters'].items():
        crystal = ca['structures'].get(sid, None)
        if not crystal in NATIVE_BURGMAG:
            raise ValueError(f"Unsupported crystal structure '{crystal}' in ca file (bcc and fcc only)")
        # The orientation may include the lattice parameter
        lattice = np.cbrt(np.abs(np.linalg.det(O)))
        cluster_info[cid] = (crystal, O, lattice, normalize_rotation(O))
    crystals = set(c[0] for c in cluster_info.values())
    if len(crystals) > 1:
        raise ValueError("ca files with multiple crystal structures are not supported")
    crystal = crystals.pop()
    cid0 = sorted(cluster_info.keys())[0]
    lattice0, Rorient = cluster_info[cid0][2], cluster_info[cid0][3]

    if scale is None:
        # Burgers vector magnitude in the ca file length units
        scale = NATIVE_BURGMAG[crystal]*lattice0 if np.abs(lattice0-1.0) > 1e-3 else 1.0
        if scale != 1.0:
            print(f" Lattice parameter a = {lattice0:g} found in ca file: "
                  f"rescaling lengths by 1/burgmag = 1/{scale:g}")

    pbc = ca['pbc']
    cell = pyexadis.Cell(h=ca['H']/scale, origin=ca['origin']/scale, is_periodic=pbc)
    dislocs = ca['dislocs']
    nd = len(dislocs)

    # Assign node ids to the dislocation end points with a union-find
    # over the end points (disloc d, end e) -> 2*d+e, with e=0 for the
    # first point of the line and e=1 for the last point
    parent = list(range(2*nd))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    def union(a, c):
        ra, rc = find(a), find(c)
        if ra != rc: parent[rc] = ra

    endpos = np.array([[d[2][0], d[2][-1]] for d in dislocs]).reshape(-1,3) / scale
    if ca['junctions'] is not None:
        # As in DNA ReadCA: the first line (k=0) of dislocation d refers to
        # its last point (forward node) and the second (k=1) to its first
        # point. Each gives the end ie of the dislocation did that is the
        # next end point in the junction ring.
        for d in range(nd):
            for k in range(2):
                ie, did = ca['junctions'][2*d+k]
                union(2*d+(1-k), 2*did+ie)
    else:
        # No junction info: merge coincident end points
        for a in range(2*nd):
            for c in range(a+1, 2*nd):
                rc = np.array(cell.closest_image(Rref=endpos[a], R=endpos[c]))
                if np.linalg.norm(rc-endpos[a]) < tol: union(a, c)
    # Closed lines
    for d in range(nd):
        if np.linalg.norm(endpos[2*d+1]-endpos[2*d]) < 1e-5: union(2*d, 2*d+1)

    nodes_pos = []
    endnode = {}
    for a in range(2*nd):
        r = find(a)
        if not r in endnode:
            endnode[r] = len(nodes_pos)
            nodes_pos.append(endpos[r])
        else:
            rc = np.array(cell.closest_image(Rref=nodes_pos[endnode[r]], R=endpos[a]))
            dist = np.linalg.norm(rc-nodes_pos[endnode[r]])
            if dist > tol:
                print(f" Warning: merged end points of dislocation {a//2} are {dist} apart")
    endnode = [endnode[find(a)] for a in range(2*nd)]

    # Build discretization nodes and segments
    bsign = -1.0 if flip_burgers else 1.0
    segs = {}  # (n1,n2) with n1<n2 -> [burgers along n1->n2, plane, line id]
    lines = []  # (burgers, node ids, segment vectors, crystal, rotation)
    for d, (bc, cid, pts) in enumerate(dislocs):
        if pts.shape[0] < 2: continue
        crys, O, lattice, R = cluster_info[cid]
        b = bsign * (O @ bc) / (NATIVE_BURGMAG[crys]*lattice)  # lab frame, normalized
        if np.linalg.norm(b) < 1e-10: continue
        pts = pts / scale
        nids = [endnode[2*d]]
        for k in range(1, pts.shape[0]-1):
            nids.append(len(nodes_pos))
            nodes_pos.append(pts[k])
        nids.append(endnode[2*d+1])
        lines.append((b, nids, np.diff(pts, axis=0), crys, R))

    ndouble = 0
    for b, nids, dirs, crys, R in lines:
        planes = link_glide_planes(b, dirs, crys, R, enforce_planes)
        for k in range(len(nids)-1):
            n1, n2 = nids[k], nids[k+1]
            if n1 == n2:
                print(f" Warning: skipping zero-length segment at node {n1}")
                continue
            key, sgn = ((n1, n2), 1.0) if n1 < n2 else ((n2, n1), -1.0)
            if key in segs:
                # Merge double links (DNA merge_double_links)
                segs[key][0] = segs[key][0] + sgn*b
                segs[key][2] = None
                ndouble += 1
            else:
                segs[key] = [sgn*b, planes[k], dirs[k]*sgn]
    if ndouble > 0:
        print(f" Merged {ndouble} double links")

    nodes_pos = np.array(nodes_pos)
    segs_n, segs_b, segs_p = [], [], []
    for (n1, n2), (b, p, l) in segs.items():
        if np.linalg.norm(b) < 1e-5: continue  # annihilated double link
        if l is None:
            # Recompute the plane of merged double links
            l = np.array(cell.closest_image(Rref=nodes_pos[n1], R=nodes_pos[n2])) - nodes_pos[n1]
            p = link_glide_planes(b, l[None,:], crystal, Rorient, enforce_planes)[0]
        segs_n.append([n1, n2])
        segs_b.append(b)
        segs_p.append(p)
    segs_n = np.array(segs_n, dtype=int).reshape(-1,2)
    segs_b = np.array(segs_b, dtype=float).reshape(-1,3)
    segs_p = np.array(segs_p, dtype=float).reshape(-1,3)

    # Remove isolated nodes
    used = np.zeros(nodes_pos.shape[0], dtype=bool)
    used[segs_n.ravel()] = True
    newid = np.cumsum(used)-1
    nodes_pos = nodes_pos[used]
    segs_n = newid[segs_n]
    nn = nodes_pos.shape[0]

    # As in DNA export_paradis: pin end nodes and nodes that do not
    # conserve the Burgers vector
    nconn = np.bincount(segs_n.ravel(), minlength=nn)
    bsum = np.zeros((nn, 3))
    np.add.at(bsum, segs_n[:,0], segs_b)
    np.add.at(bsum, segs_n[:,1], -segs_b)
    pinned = (nconn == 1) | (np.linalg.norm(bsum, axis=1) > 1e-5)
    constraints = np.where(pinned, int(NodeConstraints.PINNED_NODE), 0).reshape(-1,1)
    if np.any(pinned):
        print(f" Pinned {np.sum(pinned)} end or non-conservative nodes")

    nodes_pos = np.array(cell.pbc_fold(nodes_pos))
    data = {
        'cell': {'h': np.array(cell.h), 'origin': np.array(cell.origin), 'is_periodic': pbc},
        'nodes': {
            'tags': np.column_stack((np.zeros(nn, dtype=int), np.arange(nn))),
            'positions': nodes_pos,
            'constraints': constraints,
        },
        'segs': {'nodeids': segs_n, 'burgers': segs_b, 'planes': segs_p},
    }
    N = DisNetManager(ExaDisNet().import_data(data))
    return N, crystal, Rorient, scale


def read_network(filename, fmt=None, scale=None, enforce_planes=False, flip_burgers=False):
    """Read a network file. Returns (N, info) where info holds the crystal,
    orientation and length scale when available (ca files)."""
    fmt = detect_format(filename, fmt)
    info = {}
    if fmt == 'data':
        N = DisNetManager(ExaDisNet().read_data(filename))
    elif fmt == 'h5':
        from pyexadis_utils import read_hdf5
        N = read_hdf5(filename)
    elif fmt == 'json':
        N = read_json(filename)
    elif fmt == 'ca':
        N, info['crystal'], info['Rorient'], info['scale'] = \
            read_ca(filename, scale=scale, enforce_planes=enforce_planes, flip_burgers=flip_burgers)
    else:
        raise ValueError(f"Reading format '{fmt}' is not supported")
    return N, info


# ---------------------------------------------------------------------------
#  Processing
# ---------------------------------------------------------------------------

def remesh_network(N, segsize):
    """Remesh the dislocation lines to an average segment length segsize"""
    from remesh import RemeshNetwork
    RemeshNetwork({}, segsize=segsize).Remesh(N, {})
    return N


def paradis_box(N):
    """Center the box on the origin and rescale it to even integer sizes
    as required by ParaDiS"""
    data = N.export_data()
    h = np.array(data['cell']['h'], dtype=float)
    if np.any(np.abs(h - np.diag(np.diag(h))) > 1e-5):
        raise ValueError("--paradis-box requires an orthorhombic cell")
    cell = pyexadis.Cell(**data['cell'])
    L = np.diag(h)
    Lnew = np.round(L) + (np.round(L) % 2)
    pos = np.array(cell.pbc_fold(data['nodes']['positions']))
    pos = (pos - np.array(data['cell']['origin'])) * (Lnew/L) - 0.5*Lnew
    data['cell']['h'] = np.diag(Lnew)
    data['cell']['origin'] = -0.5*Lnew
    data['nodes']['positions'] = pos
    print(f" ParaDiS box: size {L} -> {Lnew}, centered on the origin")
    return DisNetManager(ExaDisNet().import_data(data))


# ---------------------------------------------------------------------------
#  Writers
# ---------------------------------------------------------------------------

def write_json(N, filename):
    try:
        N.write_json(filename)
    except:
        raise TypeError(f"Cannot use write_json() with pyexadis_base.DisNetManager\n" \
                        f"Make sure OpenDiS framework.disnet_manager is in your path")


def write_network(N, filename, fmt=None, crystal=None, Rorient=None, scale=1.0):
    fmt = detect_format(filename, fmt)
    if fmt == 'data':
        from pyexadis_utils import write_data
        write_data(N, filename)
    elif fmt == 'h5':
        from pyexadis_utils import write_hdf5
        write_hdf5(N, filename)
    elif fmt == 'json':
        write_json(N, filename)
    elif fmt == 'ca':
        if crystal is None:
            raise ValueError("Writing a ca file requires the crystal structure (--crystal bcc|fcc)")
        from pyexadis_utils import write_ca
        R = np.eye(3) if Rorient is None else normalize_rotation(Rorient)
        write_ca(N, filename, crystal=crystal, Rorient=R, scale=scale)
    elif fmt == 'vtk':
        from pyexadis_utils import write_vtk
        write_vtk(N, filename)
    else:
        raise ValueError(f"Writing format '{fmt}' is not supported")


def convert(infile, outfile, fmt_in=None, fmt_out=None, crystal=None, Rorient=None,
            scale=None, remesh=None, paradis=False, enforce_planes=False, flip_burgers=False):
    """Convert network file infile into outfile.
    crystal/Rorient override the values read from a ca input file.
    scale is the ratio of ca file lengths to lengths in other formats
    (default: automatic for ca input, 1 for ca output)."""
    N, info = read_network(infile, fmt_in, scale=scale,
                           enforce_planes=enforce_planes, flip_burgers=flip_burgers)
    if remesh is not None:
        N = remesh_network(N, remesh)
    if paradis:
        N = paradis_box(N)
    if crystal is None: crystal = info.get('crystal', None)
    if Rorient is None: Rorient = info.get('Rorient', None)
    write_network(N, outfile, fmt_out, crystal=crystal, Rorient=Rorient,
                  scale=1.0 if scale is None else scale)
    return N


def main():
    parser = argparse.ArgumentParser(
        description="Convert dislocation network files between formats "
                    "(data, h5, json, ca; vtk output only).",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    parser.add_argument('input', help="input file")
    parser.add_argument('output', help="output file")
    parser.add_argument('--from', dest='fmt_in', choices=READ_FORMATS+['paradis','hdf5'],
                        help="input format (default: from file extension)")
    parser.add_argument('--to', dest='fmt_out', choices=WRITE_FORMATS+['paradis','hdf5'],
                        help="output format (default: from file extension)")
    parser.add_argument('--crystal', choices=['bcc', 'fcc'],
                        help="crystal structure, required to write ca files "
                             "unless the input is a ca file")
    parser.add_argument('--rorient', type=float, nargs=9, metavar='R',
                        help="crystal orientation matrix (9 values, row-wise) used "
                             "to write ca files (default: from ca input, else identity)")
    parser.add_argument('--scale', type=float, default=None,
                        help="length scale of ca files: ca lengths = scale * lengths "
                             "in other formats (default for ca input: Burgers vector "
                             "magnitude if the orientation includes the lattice "
                             "parameter, else 1; default for ca output: 1)")
    parser.add_argument('--remesh', type=float, default=None, metavar='SEGSIZE',
                        help="remesh lines to this average segment length (Burgers units)")
    parser.add_argument('--paradis-box', dest='paradis', action='store_true',
                        help="center the box and round its size to even integers (ParaDiS)")
    parser.add_argument('--enforce-planes', action='store_true',
                        help="ca input: always snap glide planes to crystallographic planes")
    parser.add_argument('--flip-burgers', action='store_true',
                        help="ca input: flip the sign of Burgers vectors (switch line "
                             "sense / Burgers vector convention, e.g. to RH/SF)")
    args = parser.parse_args()

    if os.path.abspath(args.input) == os.path.abspath(args.output):
        parser.error("input and output files must be different")

    pyexadis.initialize()
    try:
        N = convert(args.input, args.output, args.fmt_in, args.fmt_out,
                    crystal=args.crystal, Rorient=args.rorient, scale=args.scale,
                    remesh=args.remesh, paradis=args.paradis,
                    enforce_planes=args.enforce_planes, flip_burgers=args.flip_burgers)
        print(f"Converted {args.input} -> {args.output} "
              f"({N.num_nodes()} nodes, {N.num_segments()} segments)")
    finally:
        pyexadis.finalize()


if __name__ == "__main__":
    main()
