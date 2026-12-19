"""Independent cap checks from the two signed latitude variables, in radians."""

from itertools import product
from math import asin, ceil, cos, exp, log, log1p, pi, sin, sqrt, tan

import numpy as np
from scipy.optimize import brentq
from scipy.special import beta, betainc, betaincinv, roots_legendre


class Caps:
    """Condition on a normal's polar angle s and the query's elevation a."""

    def __init__(self, p, order=56):
        self.p = p
        self.m = p - 2
        self.norm = beta(0.5, (p - 1) / 2)
        x, w = roots_legendre(order)
        self.x, self.w = (1 + x) / 2, w / 2

    def area(self, t):
        if t > pi / 2:
            return 1 - self.area(pi - t)
        return betainc((self.p - 1) / 2, 0.5, sin(t) ** 2) / 2

    def angle(self, u):
        if u > 0.5:
            return pi - self.angle(1 - u)
        return asin(sqrt(betaincinv((self.p - 1) / 2, 0.5, 2 * u)))

    def width(self, b):
        return asin(sqrt(betaincinv(0.5, (self.p - 1) / 2, b)))

    def tail(self, z):
        return betainc(self.m / 2, 0.5, np.maximum(0, 1 - z * z)) / 2

    def edge(self, s, r):
        # a = s - (s-r) x^2 resolves the endpoint at a=s in p=3.
        s = np.asarray(s)[..., None]
        length = np.maximum(0, s - r)
        a = s - length * self.x**2
        tail = self.tail(np.tan(a) / np.where(s > 0, np.tan(s), 1.0))
        return np.sum(
            4 * self.w * self.x * length * np.cos(a) ** self.m * tail, axis=-1
        ) / self.norm

    def loss(self, t, b):
        if t > pi / 2:
            # The opposite cap has complementary decisions on answered queries.
            u = self.area(t)
            return ((u - 0.5) * (1 - b) + (1 - u) * self.loss(pi - t, b)) / u
        r = self.width(b)
        if t <= r:
            return 0.0
        s = r + (t - r) * self.x**2
        weights = 2 * (t - r) * self.w * self.x * np.sin(s) ** self.m
        return np.dot(weights, self.edge(s, r)) / (self.norm * self.area(t))

    def slope(self, t, b):
        r = self.width(b)
        s = r + (t - r) * self.x**2
        weights = 2 * (t - r) * self.w * self.x * np.sin(s) ** self.m
        return np.dot(weights, self.tail(tan(r) / np.tan(s))) / (self.norm * self.area(t))

    def radius(self, b, d, average=False):
        r = self.width(b)
        if d == 0:
            return r
        fn = (lambda t: self.loss(t, b)) if average else (lambda t: self.edge(t, r))
        # Use a dimensionless root to avoid a tolerance tied to the angle's size.
        bound = 2 * pi * (b + d)
        return bound * brentq(lambda x: fn(bound * x) - d, r / bound, 1, xtol=1e-15)


def hessian(caps, t, b, *, edge_only=False):
    """Finite differences in q'/q and (b'-b)/scale, including mixed terms."""
    u = caps.area(t)
    scale = min(b, 1 - b)

    def value(x, y):
        angle, budget = caps.angle(u / (1 + x)), b + scale * y
        if edge_only:
            return caps.edge(angle, caps.width(budget))
        return caps.loss(angle, budget)

    def difference(step):
        middle = value(0, 0)
        xx = value(step, 0) + value(-step, 0) - 2 * middle
        yy = value(0, step) + value(0, -step) - 2 * middle
        xy = sum(
            i * j * value(i * step, j * step) for i, j in product((-1, 1), repeat=2)
        ) / 4
        return np.array([[xx, xy], [xy, yy]]) / step**2

    measured = (4 * difference(0.002) - difference(0.004)) / 3
    r = caps.width(b)
    z = tan(r) / tan(t)
    if edge_only:
        m = caps.m
        density = (1 - z**2) ** ((m - 2) / 2) / beta(0.5, m / 2)
        change = u * caps.norm / sin(t) ** m
        yy = scale**2 * density * caps.norm / (2 * tan(t) * cos(r) ** caps.p)
        xy = scale * density * change * z / (sin(t) * cos(t))
        derivative = (1 - (sin(r) / sin(t)) ** 2) ** (m / 2) / pi
        gap = 2 / change - m * (cos(t) ** 2 + sin(r) ** 2) / (sin(t) * cos(t))
        xx = xy**2 / yy + change**2 * derivative * gap
    else:
        qterm = caps.norm * (1 - z**2) ** (caps.m / 2) / (2 * pi)
        ratio = u * (cos(r) / sin(t)) ** caps.m
        xx, yy = 2 * ratio * qterm, qterm * scale**2 / (2 * ratio)
        xy = scale * (caps.tail(z) - caps.slope(t, b))
    predicted = np.array([[xx, xy], [xy, yy]])
    error = np.max(abs(measured - predicted)) / np.max(abs(predicted))
    return error, np.linalg.det(measured)


def verify_curvature():
    errors = {False: [], True: []}
    for p, t, ratio in product((3, 4, 6, 11, 24, 40), (0.013, 0.3, 0.78), (0.12, 0.38, 0.6)):
        caps = Caps(p)
        r = np.arctan(tan(t) * ratio)
        b = betainc(0.5, (p - 1) / 2, sin(r) ** 2)
        for edge_only in errors:
            error, determinant = hessian(caps, t, b, edge_only=edge_only)
            assert determinant > 0, (p, t, ratio, error, determinant)
            errors[edge_only].append(error)
    for edge_only, values in errors.items():
        label = "edge" if edge_only else "cap"
        print(f"{label} Hessians {len(values)}, worst scaled error {max(values):.4g}")
        assert max(values) < 2e-5
    caps = Caps(4, order=128)
    error, determinant = hessian(caps, pi / 2, 1 - 2 * caps.area(pi / 8))
    assert determinant < 0
    print(f"large cap determinant {determinant:.7g}, scaled error {error:.4g}")
    assert error < 2e-5


def verify_bounds():
    cases = layers = comparisons = roots = 0
    worst_error = worst_reject = worst_support = max_size = max_ratio = 0
    worst_residual = 0
    for p, a, fraction in product(
        (3, 4, 6, 11, 24, 40), (1 / 64, 1 / 4096), (0, 1 / 9, 0.75, 1, None)
    ):
        caps = Caps(p)
        fraction = 2.0 ** (-3 * p) if fraction is None else fraction
        epsilon, delta = a * (1 - fraction), a * fraction
        tau = caps.radius(epsilon, delta)
        t = caps.radius(epsilon, delta, average=True)
        u = caps.area(t)
        base = caps.area(tau)
        assert base <= u * (1 + 1e-10) and u <= exp(1) * base
        max_ratio = max(max_ratio, u / base)
        if delta:
            reference = Caps(p, order=112)
            worst_residual = max(
                worst_residual,
                abs(reference.edge(tau, reference.width(epsilon)) / delta - 1),
                abs(reference.loss(t, epsilon) / delta - 1),
            )
            edge = caps.edge(t, caps.width(epsilon))
            slope = caps.slope(t, epsilon)
            assert edge / slope <= epsilon + 2 * sqrt(2) * tan(t)
            assert 2 * epsilon + 2 * sqrt(2) * tan(t) < 0.27
            roots += 1
            for x, b in product(
                (t / 2, t, t * 2, 0.41, 0.85, 1.3, 1.8, 2.3, pi),
                (0, epsilon, 1.4 * epsilon, 0.18, 0.36, 0.77, 1),
            ):
                plane = edge - (edge - delta) * u / caps.area(x) - slope * (b - epsilon)
                worst_support = max(worst_support, plane - caps.loss(x, b))
                comparisons += 1
        alpha, s = 1 + 2 / p, 1 - 1 / (12 * p)
        angle = caps.radius(s * epsilon, s * delta)
        alive, states, reject, wrong = 1.0, 1, 0.0, 0.0
        while s * a < 0.25:
            mass = caps.area(angle)
            count = ceil(log(32) / mass)
            miss = exp(count * log1p(-mass))
            first = alive * (1 - miss)
            # Conditional on a hit the selected center is uniform in this cap.
            reject += first * s * epsilon
            wrong += first * caps.loss(angle, s * epsilon)
            alive *= miss
            states += count
            s *= alpha
            angle *= alpha
            layers += 1
        if epsilon >= a / 2:
            reject += alive
        else:
            wrong += alive / 2
        assert states * base <= 16 and reject <= epsilon and wrong <= delta
        worst_reject = max(worst_reject, reject / epsilon if epsilon else 0)
        worst_error = max(worst_error, wrong / delta if delta else 0)
        max_size = max(max_size, states * base)
        cases += 1
    print(f"supports {roots}, comparisons {comparisons}, excess {worst_support:.4g}")
    print(f"doubled quadrature, maximum relative root residual {worst_residual:.4g}")
    print(f"codes {cases}, levels {layers}, maximum M F(tau) {max_size:.7g}")
    print(f"maximum F(t*) / F(tau) {max_ratio:.7g}")
    print(f"maximum fractions used, rejection {worst_reject:.7g}, error {worst_error:.7g}")
    assert worst_support < 1e-12 and worst_residual < 1e-8


if __name__ == "__main__":
    verify_curvature()
    verify_bounds()
