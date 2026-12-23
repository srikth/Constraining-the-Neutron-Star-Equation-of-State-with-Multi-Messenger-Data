
import numpy as np
import matplotlib.pyplot as plt

RHO = 7.4261e-19           # g/cm^3 -> km^-2
MSUN = 1.4766              # km
C2 = 8.98755e20            # cm^2/s^2
CRUST = [(6.80110e-9, 1.58425, 2.44034e7), (1.06186e-6, 1.28733, 3.78358e11),
         (5.32697e1, 0.62223, 2.62780e12), (3.99874e-8, 1.35692, None)]


class EoS:
    def __init__(self, log_p1, g1, g2, g3):
        rho1, rho2 = 10**14.7, 10**15.0
        k1 = 10**log_p1 / C2 / rho1**g1
        k2 = k1 * rho1**(g1 - g2)
        k3 = k2 * rho2**(g2 - g3)
        kc, gc, _ = CRUST[-1]
        join = (kc / k1)**(1 / (g1 - gc))          # crust-core junction
        if not CRUST[-2][2] < join < rho1:
            raise ValueError("no valid crust junction")
        self.k = np.array([c[0] for c in CRUST] + [k1, k2, k3])
        self.g = np.array([c[1] for c in CRUST] + [g1, g2, g3])
        edges = np.array([c[2] for c in CRUST[:-1]] + [join, rho1, rho2])
        a = [0.0]
        for i, r in enumerate(edges):
            left = self.k[i] * r**(self.g[i] - 1) / (self.g[i] - 1)
            right = self.k[i + 1] * r**(self.g[i + 1] - 1) / (self.g[i + 1] - 1)
            a.append(a[-1] + left - right)
        self.a = np.array(a)
        j = np.arange(len(edges))
        self.h_edges = np.log1p(self.a[j] + self.g[j] / (self.g[j] - 1)
                                * self.k[j] * edges**(self.g[j] - 1))

    def at_h(self, h):
        """Energy density, pressure (km^-2) and sound speed^2 at log-enthalpy h."""
        i = np.searchsorted(self.h_edges, h)
        k, g, a = self.k[i], self.g[i], self.a[i]
        base = np.maximum((np.expm1(h) - a) * (g - 1) / (g * k), 1e-30)
        rho = base**(1 / (g - 1))
        p = k * rho**g
        e = rho * (1 + a) + p / (g - 1)
        return e * RHO, p * RHO, g * p / (e + p)

    def h_of_rho(self, rho):
        edges = np.array([c[2] for c in CRUST[:-1]])
        join = (CRUST[-1][0] / self.k[4])**(1 / (self.g[4] - CRUST[-1][1]))
        i = np.searchsorted(np.r_[edges, join, 10**14.7, 10**15.0], rho)
        return np.log1p(self.a[i] + self.g[i] / (self.g[i] - 1)
                        * self.k[i] * rho**(self.g[i] - 1))


def rhs(eos, h, y):
    r, m, t = y
    e, p, cs2 = eos.at_h(h)
    f = 1 - 2 * m / r
    drdh = -r * r * f / (m + 4 * np.pi * r**3 * p)
    big_f = (1 - 4 * np.pi * r**2 * (e - p)) / f
    q = (4 * np.pi * (5 * e + 9 * p + (e + p) / cs2) / f - 6 / (r**2 * f)
         - 4 * (m + 4 * np.pi * r**3 * p)**2 / (r**4 * f**2))
    dtdr = -(t**2 + t * big_f + r**2 * q) / r
    return np.array([drdh, 4 * np.pi * r**2 * e * drdh, dtdr * drdh])


def solve_family(eos, n_stars=50, steps=300):
    """Mass (Msun), radius (km) and tidal Lambda along the stable branch."""
    rho_c = np.logspace(np.log10(3e14), np.log10(3.5e15), n_stars)
    hc = eos.h_of_rho(rho_c)
    s = (1 - np.cos(np.pi * np.linspace(0, 1, steps))) / 2
    frac = 1e-5 + (1 - 1e-5) * s                 # fraction of hc traversed
    e, p, cs2 = eos.at_h(hc)
    r = np.sqrt(3 * hc * frac[0] / (2 * np.pi * (e + 3 * p)))
    y = np.array([r, 4 / 3 * np.pi * e * r**3, np.full(n_stars, 2.0)])
    for a, b in zip(frac[:-1], frac[1:]):
        h, dh = hc * (1 - a), -hc * (b - a)
        k1 = rhs(eos, h, y)
        k2 = rhs(eos, h + dh / 2, y + dh / 2 * k1)
        k3 = rhs(eos, h + dh / 2, y + dh / 2 * k2)
        k4 = rhs(eos, h + dh, y + dh * k3)
        y = y + dh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    r, m, t = y
    c = m / r
    num = 8 / 5 * c**5 * (1 - 2 * c)**2 * (2 + 2 * c * (t - 1) - t)
    den = (2 * c * (6 - 3 * t + 3 * c * (5 * t - 8))
           + 4 * c**3 * (13 - 11 * t + c * (3 * t - 2) + 2 * c**2 * (1 + t))
           + 3 * (1 - 2 * c)**2 * (2 - t + 2 * c * (t - 1)) * np.log(1 - 2 * c))
    lam = 2 / 3 * (num / den) / c**5
    top = np.argmax(m) + 1
    if cs2[:top].max() > 1.21:          # sound speed <= 1.1c, as Read et al.
        raise ValueError("acausal")
    return m[:top] / MSUN, r[:top], lam[:top]


def split_normal(x, mode, up, down):
    s = np.where(x > mode, up, down)
    return np.exp(-0.5 * ((x - mode) / s)**2) * np.sqrt(2 / np.pi) / (up + down)


# Published values (approximate; check for newer analyses)
PULSARS = {  # name: (mass, sigma, radius, +sigma, -sigma)
    "J0030": (1.34, 0.155, 12.71, 1.14, 1.19),
    "J0740": (2.07, 0.07, 12.39, 1.30, 0.98),
    "J0437": (1.42, 0.04, 11.36, 0.95, 0.63),
}


def likelihood(m, r, lam):
    grid = np.linspace(max(1.0, m[0]), min(2.4, m[-1]), 400)
    r_grid = np.interp(grid, m, r)
    total = 1.0
    for mass, sm, rad, up, down in PULSARS.values():
        weight = split_normal(grid, mass, sm, sm) * split_normal(r_grid, rad, up, down)
        total *= weight.sum() * (grid[1] - grid[0])
    m1, m2 = 1.46, 1.27                        # GW170817, typical component masses
    l1, l2 = np.interp([m1, m2], m, lam)
    lt = 16 / 13 * ((m1 + 12 * m2) * m1**4 * l1
                    + (m2 + 12 * m1) * m2**4 * l2) / (m1 + m2)**5
    return total * split_normal(lt, 300, 420 / 1.645, 230 / 1.645)


def main(n_samples=3000):
    rng = np.random.default_rng(0)
    m, r, lam = solve_family(EoS(34.384, 3.005, 2.988, 2.851))
    print(f"Check (SLy): Mmax={m.max():.2f}, R1.4={np.interp(1.4, m, r):.2f} km, "
          f"Lambda1.4={np.interp(1.4, m, lam):.0f}")

    curves, weights, summary = [], [], []
    for _ in range(n_samples):
        theta = rng.uniform([33.6, 2.0, 1.5, 1.5], [34.9, 4.5, 4.5, 4.5])
        try:
            m, r, lam = solve_family(EoS(*theta))
        except ValueError:
            continue
        if m.max() < 1.6 or m[0] > 1.2:
            continue
        curves.append((m, r))
        weights.append(likelihood(m, r, lam))
        summary.append((np.interp(1.4, m, r), m.max(), np.interp(1.4, m, lam)))

    w = np.array(weights) / np.sum(weights)
    data = np.array(summary)
    print(f"\nAccepted EoS: {len(w)}, effective sample size: {1 / np.sum(w**2):.0f}")
    for i, name in enumerate(("R1.4 (km)", "Mmax (Msun)", "Lambda1.4")):
        order = np.argsort(data[:, i])
        lo, med, hi = np.interp([0.05, 0.5, 0.95], np.cumsum(w[order]), data[order, i])
        print(f"{name:12s} {med:8.2f}  (90% range {lo:.2f} to {hi:.2f})")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for (m, r), wi in zip(curves, w):
        ax[0].plot(r, m, color="grey", alpha=0.03)
        if wi > 0.1 * w.max():
            ax[0].plot(r, m, color="C0", alpha=0.15)
    for name, (mass, sm, rad, up, down) in PULSARS.items():
        ax[0].errorbar(rad, mass, yerr=sm, xerr=[[down], [up]], fmt="o", label=name)
    ax[0].set(xlim=(8, 16), xlabel="Radius (km)", ylabel="Mass (Msun)")
    ax[0].legend()
    ax[1].hist(data[:, 0], bins=30, density=True, alpha=0.5, label="prior")
    ax[1].hist(data[:, 0], bins=30, weights=w, density=True, alpha=0.5,
               label="posterior")
    ax[1].set(xlabel="Radius of a 1.4 Msun star (km)")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig("neutron_star_eos.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
