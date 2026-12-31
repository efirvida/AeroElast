"""Element-independent corotational statics around the linear production shell element (large rotations, small strains).

Every element keeps its linear stiffness ``K_e``. Its rigid rotation ``R`` (best fit of the current corner positions) is removed exactly, ``K_e`` acts on what is
left, and the forces are turned back: Rankin and Nour-Omid (1988), Felippa and Haugen (2005). Nodal rotations are kept as matrices and updated by
``exp(spin) R_a``, so there is no limit on their size and a rigid motion gives no force. At rest the tangent is the production stiffness.
Not included: strains that are not small, and the stress stiffening inside one element (it comes in through the relative rotation of the elements).
"""
import numpy as np
from scipy.spatial.transform import Rotation


def skew(v):
    o = np.zeros(v.shape[:-1])
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([np.stack([o, -z, y], -1), np.stack([z, o, -x], -1), np.stack([-y, x, o], -1)], -2)


class CorotationalShell:
    def __init__(self, asm, X):
        """``asm``: the assembled ``MeshAssembler`` (one dense block per element, assembler order); ``X``: node positions."""
        self.X, self.n = np.asarray(X, float), asm.dofs_count
        r, _, v = (np.asarray(t) for t in asm._rust.assemble_k())
        nn = np.array([len(e.node_ids) for e in asm.elements])
        start = np.r_[0, np.cumsum((6 * nn) ** 2)]
        if start[-1] != len(v):
            raise ValueError("the stiffness is not stored as one dense block per element")
        self.groups = []
        for k in np.unique(nn):
            el = np.flatnonzero(nn == k)
            at = start[el][:, None] + np.arange((6 * k) ** 2)
            dofs = r[at].reshape(len(el), 6 * k, 6 * k)[:, :, 0]
            if (dofs[:, ::6] % 6).any() or (dofs != np.repeat(dofs[:, ::6], 6, 1) + np.tile(np.arange(6), k)).any():
                raise ValueError("unexpected order of the element degrees of freedom")
            Ke = v[at].reshape(len(el), 6 * k, 6 * k)
            nodes = dofs[:, ::6] // 6
            Xe = self.X[nodes]
            self.eta, self.held = 0.0, None
            self.groups.append((k, nodes, dofs, 0.5 * (Ke + Ke.transpose(0, 2, 1)), Xe - Xe.mean(1, keepdims=True)))

    def rest(self):
        return self.X.copy(), np.tile(np.eye(3), (len(self.X), 1, 1))

    def hold(self, state, eta):
        """Artificial viscosity for the next equilibrium: every element also resists its change of local deformation since ``state`` with ``eta`` times ``K_e``.

        It is one implicit step of a stiffness-proportional damper: no force under rigid motion, none once the state stops changing, and none for ``eta = 0``."""
        self.eta = 0.0
        self.evaluate(state)
        self.eta, self.held = float(eta), self.deformation

    def move(self, state, du):
        x, Ra = state
        d = du.reshape(-1, 6)
        return x + d[:, :3], np.einsum("aij,ajk->aik", Rotation.from_rotvec(d[:, 3:]).as_matrix(), Ra)

    def evaluate(self, state, tangent=False):
        """Internal force, and optionally the tangent as COO triplets (degrees of freedom: displacement, spatial spin)."""
        x, Ra = state
        f, trip = np.zeros(self.n), []
        self.energy, self.local_rotation, self.deformation = 0.0, 0.0, []
        for ig, (k, nodes, dofs, Ke, Xc) in enumerate(self.groups):
            ne = len(nodes)
            xc = x[nodes] - x[nodes].mean(1, keepdims=True)
            U, _, Vt = np.linalg.svd(np.einsum("eai,eaj->eij", xc, Xc))
            s = np.ones((ne, 3))
            s[:, 2] = np.sign(np.linalg.det(U) * np.linalg.det(Vt))
            R = np.einsum("eij,ej,ejk->eik", U, s, Vt)
            xb = np.einsum("eji,eaj->eai", R, xc)
            Rb = np.einsum("eji,eajk->eaik", R, Ra[nodes])
            th = Rotation.from_matrix(Rb.reshape(-1, 3, 3)).as_rotvec().reshape(ne, k, 3)
            d = np.concatenate([xb - Xc, th], 2).reshape(ne, 6 * k)
            q = np.einsum("eij,ej->ei", Ke, d)
            self.energy += 0.5 * float((d * q).sum())  # elastic part only
            self.deformation.append(d)
            if self.eta:
                q += self.eta * np.einsum("eij,ej->ei", Ke, d - self.held[ig])
                Ke = (1 + self.eta) * Ke
            self.local_rotation = max(self.local_rotation, float(np.linalg.norm(th, axis=2).max()))
            nq, mq = q.reshape(ne, k, 6)[:, :, :3], q.reshape(ne, k, 6)[:, :, 3:]
            t2 = (th**2).sum(2)
            t = np.sqrt(np.maximum(t2, 1e-30))
            c = np.where(t < 1e-3, 1 / 12 + t2 / 720, (1 - 0.5 * t / np.tan(np.maximum(t, 1e-15) / 2)) / np.maximum(t2, 1e-30))
            S = skew(th)
            H = np.eye(3) - 0.5 * S + c[..., None, None] * np.einsum("eaij,eajk->eaik", S, S)  # inverse left Jacobian of the rotation vector
            M = np.einsum("eai,eai->e", xb, Xc)[:, None, None] * np.eye(3) - np.einsum("eai,eaj->eij", xb, Xc)
            G = np.zeros((ne, 3, 6 * k))  # local spin of the element frame
            Mi = np.linalg.inv(M)
            for a in range(k):
                G[:, :, 6 * a : 6 * a + 3] = np.einsum("eij,ejk->eik", Mi, skew(Xc[:, a]))
            B = np.zeros((ne, 6 * k, 6 * k))
            for a in range(k):
                i = 6 * a
                for b in range(k):
                    B[:, i : i + 3, 6 * b : 6 * b + 3] -= np.eye(3) / k
                B[:, i : i + 3, i : i + 3] += np.eye(3)
                B[:, i : i + 3] += np.einsum("eij,ejk->eik", skew(xb[:, a]), G)
                B[:, i + 3 : i + 6, i + 3 : i + 6] = H[:, a]
                B[:, i + 3 : i + 6] -= np.einsum("eij,ejk->eik", H[:, a], G)
            g = np.einsum("eji,ej->ei", B, q)
            np.add.at(f, dofs, np.einsum("eij,eaj->eai", R, g.reshape(ne, 2 * k, 3)).reshape(ne, 6 * k))
            if not tangent:
                continue
            Kt = np.swapaxes(B, 1, 2) @ (Ke @ B)
            for a in range(2 * k):  # the force turns with the element frame
                Kt[:, 3 * a : 3 * a + 3] -= skew(g[:, 3 * a : 3 * a + 3]) @ G
            # everything that acts through the spin of the element frame is collected in W and multiplied by its transpose once
            W = sum(skew(nq[:, a]) @ B[:, 6 * a : 6 * a + 3] for a in range(k))
            # the frame fit itself changes with the deformed shape
            net = np.cross(xb, nq).sum(1) + np.einsum("eaji,eaj->ei", H, mq)
            v = np.einsum("eji,ej->ei", Mi, net)
            for a in range(k):
                N = np.einsum("ei,ej->eij", v, Xc[:, a])
                W += (N - N.transpose(0, 2, 1)) @ B[:, 6 * a : 6 * a + 3]
            # the moment conjugate to the spin, H^T m, also changes with the local rotation (Felippa and Haugen 2005, moment correction)
            small = np.maximum(t, 0.05)
            mu = np.where(t < 0.05, 1 / 360 + t2 / 7560, (small**2 + 4 * np.cos(small) + small * np.sin(small) - 4) / (4 * small**4 * np.sin(small / 2) ** 2))
            SSm = np.einsum("eaij,eajk,eak->eai", S, S, mq, optimize=True)
            Lm = c[..., None, None] * ((th * mq).sum(2)[..., None, None] * np.eye(3) + th[..., :, None] * mq[..., None, :] - 2 * mq[..., :, None] * th[..., None, :])
            Lm += mu[..., None, None] * SSm[..., :, None] * th[..., None, :] - 0.5 * skew(mq)
            for a in range(k):
                i = 6 * a + 3
                D = Lm[:, a] @ B[:, i : i + 3]
                Kt[:, i : i + 3] += D
                W -= D
            Kt += np.swapaxes(G, 1, 2) @ W
            Rt = np.swapaxes(R, 1, 2)
            for a in range(2 * k):
                Kt[:, 3 * a : 3 * a + 3] = R @ Kt[:, 3 * a : 3 * a + 3]
            for a in range(2 * k):
                Kt[:, :, 3 * a : 3 * a + 3] = Kt[:, :, 3 * a : 3 * a + 3] @ Rt
            trip.append((np.repeat(dofs, 6 * k, 1).ravel(), np.tile(dofs, (1, 6 * k)).ravel(), Kt.ravel()))
        if not tangent:
            return f
        return f, tuple(np.concatenate([p[i] for p in trip]) for i in range(3))


def newton(shell, state, load, solve, free, reference, tol=1e-7, max_it=30, log=None, min_steps=0):
    """Equilibrium under ``load`` from ``state``. ``solve(triplets, rhs)`` returns the step.

    Full steps on purpose: in a thin shell the residual first rises (membrane force of a bending step) and shortening the step for that stalls the iteration."""
    hist = []
    for _ in range(max_it):
        f, K = shell.evaluate(state, tangent=True)
        r = load - f
        hist.append(float(np.linalg.norm(r[free]) / reference))
        if log:
            log(hist[-1])
        if (hist[-1] <= tol and len(hist) > min_steps) or not np.isfinite(hist[-1]) or (len(hist) > 4 and hist[-1] > 1e3 * max(hist[0], 1)) or (shell.eta and len(hist) > 5 and hist[-1] > 1e-2):
            break
        state = shell.move(state, solve(K, r))
    return state, hist


def settle(shell, state, load, solve, negatives, free, reference, eta, tol, rough=1e-4, max_it=14, log=None, note=None, save=None):
    """Stable static equilibrium at a fixed load, reached by damped steps and closed without viscosity.

    ``negatives(triplets)`` counts the negative eigenvalues of the symmetric part of a tangent. A damped step is taken only with a positive definite damped
    tangent (with less viscosity it would be drawn back to the unstable state), and the viscosity falls only where the undamped tangent is positive definite.
    Returns (state, residuals of the undamped solve or None)."""
    close_below = 0.05
    for turn in range(150):
        if save:
            save(state)
        count = negatives(shell.evaluate(state, tangent=True)[1])
        stable = count == 0
        if note:
            note(turn, count, eta)
        if stable and eta < close_below:
            end, h = newton(shell, state, load, solve, free, reference, tol=tol, max_it=max(max_it, 30), log=log)  # a cut here sends the state back to the viscous steps
            if h[-1] <= tol and negatives(shell.evaluate(end, tangent=True)[1]) == 0:
                return end, h
            # not close enough yet: go on settling with less viscosity (returning to a high one only repeats the same slow approach)
            close_below = eta / 2 if eta > 1e-3 else 0.05
            eta = eta if eta > 1e-3 else 0.3
        shell.hold(state, eta)
        if not stable:  # the smallest viscosity that keeps the damped tangent positive definite, within a factor 2: the fastest safe way down
            if negatives(shell.evaluate(state, tangent=True)[1]) == 0:
                shell.hold(state, eta / 2)
                if negatives(shell.evaluate(state, tangent=True)[1]) == 0:
                    eta /= 2
                shell.hold(state, eta)
            else:
                eta *= 2
                shell.hold(state, eta)
                while negatives(shell.evaluate(state, tangent=True)[1]):
                    eta *= 2
                    shell.hold(state, eta)
        new, h = newton(shell, state, load, solve, free, reference, tol=rough, max_it=max_it, log=log, min_steps=1)
        shell.eta = 0.0
        if h[-1] <= rough:
            state, eta = new, eta / 3 if stable else eta
        else:
            eta *= 4
            if eta > 1000:
                break
    return state, None
