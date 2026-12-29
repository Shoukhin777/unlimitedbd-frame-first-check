"""Plane frame analysis by the stiffness method. Units: N, m. Each joint has three movements: x, y and rotation."""
import math


def solve(matrix, right):
    """Solve a symmetric system stored as rows of {column: value}. Raises ValueError for an unstable frame."""
    n = len(right)
    rows, b = [dict(r) for r in matrix], list(right)
    size = max(max(r.values(), default=0.0) for r in rows)
    for i in range(n):
        pivot = rows[i].get(i, 0.0)
        if pivot <= size * 1e-13:
            raise ValueError("the frame is unstable; check the supports and members")
        for j in [j for j in rows[i] if j > i]:
            f = rows[i][j] / pivot
            row = rows[j]
            for k, v in rows[i].items():
                if k >= j:
                    row[k] = row.get(k, 0.0) - f * v
            b[j] -= f * b[i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(v * x[k] for k, v in rows[i].items() if k > i)) / rows[i][i]
    return x


class Frame:
    def __init__(self):
        self.joints, self.fixed, self.members = [], {}, []

    def joint(self, x, y, fixed=()):
        self.joints.append((x, y))
        self.fixed[len(self.joints) - 1] = set(fixed)
        return len(self.joints) - 1

    def member(self, i, j, e, area, inertia):
        self.members.append((i, j, e, area, inertia))
        return len(self.members) - 1

    def geometry(self, m):
        i, j = self.members[m][:2]
        (x1, y1), (x2, y2) = self.joints[i], self.joints[j]
        length = math.hypot(x2 - x1, y2 - y1)
        if length < 1e-9:
            raise ValueError("a member has no length")
        return length, (x2 - x1) / length, (y2 - y1) / length

    def local(self, m):
        length, _, _ = self.geometry(m)
        _, _, e, area, inertia = self.members[m]
        a, k = e * area / length, e * inertia / length ** 3
        s, t = 6 * k * length, k * length * length
        return [[a, 0, 0, -a, 0, 0], [0, 12 * k, s, 0, -12 * k, s], [0, s, 4 * t, 0, -s, 2 * t],
                [-a, 0, 0, a, 0, 0], [0, -12 * k, -s, 0, 12 * k, -s], [0, s, 2 * t, 0, -s, 4 * t]]

    def analyse(self, forces=None, spread=None):
        """forces: {joint: (fx, fy, moment)}. spread: {member: load per metre across the member, positive to its left}.

        Return (movements per joint, end forces per member in its own axes, reactions per joint)."""
        forces, spread = forces or {}, spread or {}
        free = {}
        for n in range(len(self.joints)):
            for d, name in enumerate("xyr"):
                if name not in self.fixed[n]:
                    free[(n, d)] = len(free)
        matrix, right = [{} for _ in free], [0.0] * len(free)
        for n, f in forces.items():
            for d in range(3):
                if (n, d) in free:
                    right[free[(n, d)]] += f[d]
        kept = []
        for m, (i, j, *_) in enumerate(self.members):
            length, c, s = self.geometry(m)
            t = [[c, s, 0, 0, 0, 0], [-s, c, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 0, 0, c, s, 0], [0, 0, 0, -s, c, 0], [0, 0, 0, 0, 0, 1]]
            k, w = self.local(m), spread.get(m, 0.0)
            held = [0, -w * length / 2, -w * length ** 2 / 12, 0, -w * length / 2, w * length ** 2 / 12]
            kt = [[sum(k[a][q] * t[q][b] for q in range(6)) for b in range(6)] for a in range(6)]
            world = [[sum(t[q][a] * kt[q][b] for q in range(6)) for b in range(6)] for a in range(6)]
            where = [(i, 0), (i, 1), (i, 2), (j, 0), (j, 1), (j, 2)]
            for a in range(6):
                if where[a] in free:
                    ra = free[where[a]]
                    right[ra] -= sum(t[q][a] * held[q] for q in range(6))
                    for b in range(6):
                        if where[b] in free:
                            rb = free[where[b]]
                            matrix[ra][rb] = matrix[ra].get(rb, 0.0) + world[a][b]
            kept.append((kt, held, t, where))
        x = solve(matrix, right)
        moves = [[x[free[(n, d)]] if (n, d) in free else 0.0 for d in range(3)] for n in range(len(self.joints))]
        ends, react = [], [[0.0] * 3 for _ in self.joints]
        for kt, held, t, where in kept:
            u = [moves[n][d] for n, d in where]
            f = [sum(kt[a][b] * u[b] for b in range(6)) + held[a] for a in range(6)]
            ends.append(f)
            for b, (n, d) in enumerate(where):
                react[n][d] += sum(t[a][b] * f[a] for a in range(6))
        for n, f in forces.items():
            for d in range(3):
                react[n][d] -= f[d]
        return moves, ends, react
