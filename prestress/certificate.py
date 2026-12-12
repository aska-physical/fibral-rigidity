"""Produce and check the stress-v1 text format. See docs/PRESTRESS.md."""

import re
from dataclasses import dataclass
from fractions import Fraction as Q

from .exact import Framework, combine, dot, inertia, ldl, require, rref
from .lattice import Checker

MAX_BYTES = 1 << 20
MAX_VERTICES = 64
MAX_EDGES = 192
LIMIT = (1 << 127) - 1


def _line(*values):
    return " ".join(map(str, values))


def export(frame, weights, checker=None) -> bytes:
    """Construct a self-contained certificate for an equilibrium stress."""
    n, e = len(frame.points), len(frame.edges)
    require(n <= MAX_VERTICES and e <= MAX_EDGES, "framework exceeds format limits")
    w = frame.stress(weights)
    modes = frame.mechanisms
    form = frame.form(w)
    transform, pivots = ldl(form)
    lines = [_line("stress-v1", frame.d, n, e, int(frame.periodic)), "points"]
    lines.extend(_line(*row) for row in frame.points)
    lines.append("edges")
    lines.extend(_line(i, j, *shift, weight) for (i, j, shift), weight in zip(frame.edges, w))
    lines.append(_line("dimensions", *frame.dimensions))
    for tag, rows in (
        ("omega", frame.omega(w)),
        ("modes", modes),
        ("form", form),
        ("transform", transform),
    ):
        lines.append(tag)
        lines.extend(_line(*row) for row in rows)
    lines.extend((_line("pivots", *pivots), _line("inertia", *inertia(pivots))))

    energy = checker.energy(frame, w) if checker else None
    k = next((i for i, p in enumerate(pivots) if p <= 0), None)
    if k is None:
        lines.append("witness none")
    else:
        # Prefer the named physical mode when it already disproves positivity.
        v = (
            checker.velocity
            if energy and energy[0] <= 0
            else combine(transform[k], modes, frame.width)
        )
        witness = frame.extend(v)
        lines.extend((_line("witness", witness.kind), _line(*v), _line(*witness.acceleration)))
        if witness.kind == "blocked":
            lines.append(_line(*witness.residual))
    if checker:
        a, b, root = energy
        lines.extend(
            (
                _line("checker", checker.cells),
                _line(*checker.velocity),
                _line(*checker.direction),
                _line(a, b, root if b else "flat"),
            )
        )
    else:
        lines.append("checker none")
    data = ("\n".join(lines) + "\nend\n").encode("ascii")
    verify(data)  # Includes format bounds, completeness and exact congruence.
    return data


class _Reader:
    def __init__(self, data):
        require(len(data) <= MAX_BYTES, "certificate exceeds 1 MiB")
        self.tokens = iter(data.split())

    def take(self):
        value = next(self.tokens, None)
        require(value is not None, "truncated certificate")
        return value

    def expect(self, tag):
        require(self.take() == tag.encode("ascii"), f"expected {tag}")

    def count(self):
        token = self.take()
        require(re.fullmatch(rb"0|[1-9][0-9]{0,2}", token), "invalid count")
        value = int(token)
        require(value <= MAX_EDGES, "count too large")
        return value

    def rational(self):
        token = self.take()
        require(re.fullmatch(rb"-?[0-9]{1,39}(/[1-9][0-9]{0,38})?", token), "invalid rational")
        num, _, den = token.partition(b"/")
        q = Q(int(num), int(den or b"1"))
        require(
            str(q).encode("ascii") == token
            and abs(q.numerator) <= LIMIT
            and q.denominator <= LIMIT,
            "noncanonical or oversized rational",
        )
        return q

    def row(self, n):
        return tuple(self.rational() for _ in range(n))

    def matrix(self, name, rows, cols):
        self.expect(name)
        return tuple(self.row(cols) for _ in range(rows))


@dataclass(frozen=True)
class Report:
    rank: int
    mechanisms: int
    stresses: int
    inertia: tuple[int, int, int]
    witness: str
    energy: tuple[Q, Q, Q | None] | None

    @property
    def stable(self):
        return self.inertia[0] == self.mechanisms


def _read_frame(reader):
    reader.expect("stress-v1")
    d, n, e, periodic = (reader.count() for _ in range(4))
    require(d in (2, 3) and 0 < n <= MAX_VERTICES, "invalid framework size")
    points = reader.matrix("points", n, d)
    reader.expect("edges")
    edges, weights = [], []
    for _ in range(e):
        edges.append((reader.count(), reader.count(), reader.row(d)))
        weights.append(reader.rational())
    frame = Framework(points, edges)
    require(frame.periodic == periodic, "wrong periodic flag")
    return frame, frame.stress(weights)


def _replay_witness(reader, frame, weights, stable):
    reader.expect("witness")
    kind = reader.take()
    if stable:
        require(kind == b"none", "unexpected witness")
    else:
        require(kind in (b"flex", b"blocked"), "missing or unknown witness")
        b = frame.speeds(reader.row(frame.width))
        require(dot(weights, b) <= 0, "positive witness energy")
        a = reader.row(frame.width)
        residual = tuple(dot(r, a) + q for r, q in zip(frame.rigidity, b))
        if kind == b"flex":
            require(not any(residual), "second-order constraint violated")
        else:
            y = frame.stress(reader.row(len(frame.edges)))
            require(y == residual and dot(y, b) > 0, "invalid acceleration obstruction")
    return kind.decode("ascii")


def verify(data: bytes) -> Report:
    """Check the algebra for any complete basis and valid congruence."""
    reader = _Reader(data)
    frame, weights = _read_frame(reader)
    rank, trivial, m, s = frame.dimensions
    reader.expect("dimensions")
    require(
        tuple(reader.count() for _ in range(4)) == (rank, trivial, m, s),
        "incorrect rank or dimensions",
    )
    n = len(frame.points)
    require(reader.matrix("omega", n, n) == frame.omega(weights), "wrong stress matrix")
    modes = reader.matrix("modes", m, frame.width)
    for v in modes:
        frame.speeds(v)
    require(len(rref(modes, frame.width)[1]) == m, "dependent mechanisms")
    form = reader.matrix("form", m, m)
    require(form == frame.form(weights, modes), "wrong reduced form")
    transform = reader.matrix("transform", m, m)
    require(len(rref(transform, m)[1]) == m, "singular elimination")
    reader.expect("pivots")
    pivots = reader.row(m)
    for i, u in enumerate(transform):
        image = combine(u, form, m)
        require(
            all(dot(image, v) == (pivots[i] if i == j else 0) for j, v in enumerate(transform)),
            "wrong diagonal congruence",
        )
    signs = inertia(pivots)
    reader.expect("inertia")
    require(tuple(reader.count() for _ in signs) == signs, "wrong inertia")
    kind = _replay_witness(reader, frame, weights, signs[0] == m)
    reader.expect("checker")
    cells = reader.take()
    energy = None
    if cells != b"none":
        require(cells in (b"2", b"4"), "invalid checker period")
        checker = Checker(int(cells), reader.row(frame.width), reader.row(len(frame.edges)))
        energy = checker.energy(frame, weights)
        require(reader.row(2) == energy[:2], "wrong checker energy pencil")
        if energy[1]:
            require(reader.rational() == energy[2], "wrong checker threshold")
        else:
            reader.expect("flat")
    reader.expect("end")
    require(next(reader.tokens, None) is None, "trailing data")
    return Report(rank, m, s, signs, kind, energy)
