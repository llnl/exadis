import os, sys
import numpy as np

# Import pyexadis
pyexadis_path = '../../python/'
if not pyexadis_path in sys.path: sys.path.append(pyexadis_path)
try:
    import pyexadis
    from pyexadis_base import ExaDisNet, DisNetManager
except ImportError:
    raise ImportError('Cannot import pyexadis')


class RemeshUniformSpline:
    """Remesh: remesh module that redistributes nodes uniformly
    along physical links which are interpolated using a Hermite spline
    """
    def __init__(self, state: dict, **kwargs) -> None:
        pass
    
    @staticmethod
    def compute_tangents(r, loop=False):
        """Nodal tangents of the C2 cubic Hermite spline through the
        (unwrapped) points r, with uniform parameterization u in [0,1] on
        each segment. Interior nodes satisfy
            t[i-1] + 4*t[i] + t[i+1] = 3*(r[i+1] - r[i-1]).
        Open lines use natural end conditions. For loops, r[-1] must be
        the (possibly periodic) image of r[0].
        """
        n = r.shape[0]
        if n < 2: return np.zeros_like(r)
        if n == 2 or (loop and n < 4):
            # Not enough nodes for a spline: linear tangents
            t = np.zeros_like(r)
            t[:-1] = r[1:]-r[:-1]
            t[-1] = t[-2]
            return t
        if loop:
            # Cyclic system on the m = n-1 unique nodes
            m = n-1
            P = r[-1]-r[0]  # periodic shift for loops wrapping the box
            rr = np.vstack((r[m-1]-P, r))  # rr[i+1] = r[i], rr[0] = r[-1] image
            A = 4*np.eye(m) + np.eye(m, k=1) + np.eye(m, k=-1)
            A[0,-1] += 1.0
            A[-1,0] += 1.0
            b = 3*(rr[2:m+2]-rr[0:m])
            t = np.zeros_like(r)
            t[:m] = np.linalg.solve(A, b)
            t[-1] = t[0]
        else:
            A = 4*np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)
            A[0,0] = A[-1,-1] = 2.0
            b = np.zeros_like(r)
            b[1:-1] = 3*(r[2:]-r[:-2])
            b[0] = 3*(r[1]-r[0])
            b[-1] = 3*(r[-1]-r[-2])
            t = np.linalg.solve(A, b)
        return t

    @staticmethod
    def hermite(r, t, s, u):
        """Evaluate the Hermite spline on segments s at local parameters u"""
        u = np.clip(u, 0.0, 1.0)[:,None]
        h00 = 2*u**3-3*u**2+1
        h10 = u**3-2*u**2+u
        h01 = -2*u**3+3*u**2
        h11 = u**3-u**2
        return h00*r[s] + h10*t[s] + h01*r[s+1] + h11*t[s+1]
    
    def Remesh(self, N: DisNetManager, state: dict) -> None:
        
        G = N.get_disnet(ExaDisNet)
        links = G.net.physical_links()
        
        data = N.export_data()
        nodes, segs = data["nodes"], data["segs"]
        
        segsnid = segs["nodeids"]
        pos, constraints = nodes["positions"], nodes["constraints"]
        r1 = pos[segsnid[:,0]]
        r2 = np.array(G.cell.closest_image(Rref=r1, R=pos[segsnid[:,1]]))
        seglen = np.linalg.norm(r2-r1, axis=1)
        
        # Loop over links
        for l in range(links.number_of_links):
            linksegs = links.links_segs[l]
            linknodes = links.links_nodes[l]
            
            # Compute line tangents
            r = pos[linknodes]
            for i in range(1, r.shape[0]):
                r[i] = np.array(G.cell.closest_image(Rref=r[i-1], R=r[i]))
            loop = (linknodes[0] == linknodes[-1])
            t = self.compute_tangents(r, loop)
            
            # Redistribute n-2 nodes
            linklen = seglen[linksegs]
            totlen = linklen.sum()
            n = len(linknodes)
            if n < 3: continue
            x = np.linspace(0.0, totlen, n)[1:-1]
            csum = np.hstack((0.0, np.cumsum(linklen)))
            s = np.clip(np.searchsorted(csum, x, side='right')-1, 0, n-2)
            ls = linklen[s]
            u = np.divide(x-csum[s], ls, out=np.zeros_like(x), where=ls>0.0)
            pos[linknodes[1:-1]] = self.hermite(r, t, s, u)
        
        # Assign new positions
        G.set_positions(pos)
        
        return state


class RemeshNetwork:
    """RemeshNetwork: Refine or coarsen the dislocation lines discretization
    by specifying the average segment distance between consecutive nodes.
    If spline=True, new node positions are interpolated along a cubic
    Hermite spline through the current nodes of each link (see
    RemeshUniformSpline) instead of along the piecewise linear lines.
    """
    def __init__(self, state: dict, segsize=None, spline=False, **kwargs) -> None:
        self.spline = spline
        if segsize is not None:
            self.segsize = segsize
        else:
            maxseg = state.get("maxseg", None)
            minseg = state.get("minseg", None)
            if minseg is None:
                minseg = maxseg
            if maxseg is None:
                raise ValueError("segsize or maxseg must be provided")
            self.segsize = 0.5*(maxseg + minseg)

    def Remesh(self, N: DisNetManager, state: dict) -> None:

        G = N.get_disnet(ExaDisNet)
        net = G.net._get_serial_network()
        links = G.net.physical_links()
        cell = net.cell
        fold = lambda p: cell.pbc_fold([p])[0]

        # Pairs of nodes directly connected by a segment
        direct = set(frozenset((net.segs(s).n1, net.segs(s).n2)) for s in range(net.number_of_segs()))

        for l in range(links.number_of_links):
            lnodes = links.links_nodes[l]
            lsegs = links.links_segs[l]
            current_numsegs = len(lsegs)
            closed = (lnodes[0] == lnodes[-1])

            # Unwrapped node positions along the link
            nodespos = np.zeros((len(lnodes), 3))
            nodespos[0] = np.array(net.nodes(lnodes[0]).pos)
            for i in range(1, len(lnodes)):
                nodespos[i] = np.array(cell.closest_image(Rref=nodespos[i-1], R=net.nodes(lnodes[i]).pos))
            linklen = np.linalg.norm(np.diff(nodespos, axis=0), axis=1)
            totlen = linklen.sum()
            csum = np.hstack((0.0, np.cumsum(linklen)))

            # Target number of segments
            numsegs = max(int(np.ceil(totlen / self.segsize)), 1)
            if closed:
                # A closed loop needs at least 3 segments
                numsegs = max(numsegs, 3)
            elif numsegs == 1 and current_numsegs > 1 and \
                 frozenset((lnodes[0], lnodes[-1])) in direct:
                # End nodes are already directly connected by another link:
                # merging down to a single segment would fuse the two links
                numsegs = 2
            if numsegs == current_numsegs: continue

            # Target positions of the interior nodes, equally spaced
            # (in arc length) along the current polyline
            x = np.linspace(0.0, totlen, numsegs+1)[1:-1]
            if self.spline:
                # Interpolate along the Hermite spline through the nodes
                t = RemeshUniformSpline.compute_tangents(nodespos, closed)
                s = np.clip(np.searchsorted(csum, x, side='right')-1, 0, current_numsegs-1)
                ls = linklen[s]
                u = np.divide(x-csum[s], ls, out=np.zeros_like(x), where=ls>0.0)
                newpos = RemeshUniformSpline.hermite(nodespos, t, s, u)
            else:
                newpos = np.column_stack([np.interp(x, csum, nodespos[:,k]) for k in range(3)])

            # Redistribute existing interior nodes that are kept
            nkeep = min(numsegs, current_numsegs)
            for i in range(1, nkeep):
                net.nodes(lnodes[i]).pos = fold(newpos[i-1])

            if numsegs > current_numsegs:
                # Insert new nodes by recursively splitting the last segment.
                # split_seg(s) turns seg s=(n1,n2) into (n1,nnew) and adds
                # seg (nnew,n2): the part that remains to be split towards the
                # end node depends on the orientation of the last segment,
                # which must be determined once before splitting.
                # Connectivity is rebuilt at the end with net.update().
                seg_index = lsegs[-1]
                forward = (net.segs(seg_index).n1 == lnodes[current_numsegs-1])
                for i in range(current_numsegs, numsegs):
                    net.split_seg(seg_index, fold(newpos[i-1]), update_conn=False)
                    if forward:
                        seg_index = net.number_of_segs()-1

            else:
                # Reconnect the segment leaving the last kept node directly
                # to the end node and zero-out the Burgers vector of the
                # remaining segments. Zero-Burgers segments and the resulting
                # isolated nodes are purged by net.update().
                nlast = lnodes[numsegs-1]
                nend = lnodes[-1]
                seg = net.segs(lsegs[numsegs-1])
                if seg.n1 == nlast:
                    seg.n2 = nend
                else:
                    seg.n1 = nend
                for s in lsegs[numsegs:]:
                    net.segs(s).burg = np.zeros(3)
                if numsegs == 1:
                    direct.add(frozenset((lnodes[0], nend)))

        net.update()
        assert G.is_sane(), "network is not sane"
        
        return state
