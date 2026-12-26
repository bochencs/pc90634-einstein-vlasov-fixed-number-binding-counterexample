"""Local algebra checks for the stellar two-scale construction. Does not check W."""
from sympy import Rational, diff, exp, simplify, symbols

h, s, t, mass, p, eps, A, d, C, w, beta, no, bo, g = symbols(
    "h s t mass p eps A d C w beta no bo g", positive=True
)
q = Rational(1, 4)
radius = s * h**(-q)
mass_physical = h ** (3 * q) * mass
D = 1 - 2 * mass_physical / radius
assert simplify(D - (1 - 2 * h * mass / s)) == 0
force = (mass_physical + radius**3 * h**Rational(5, 2) * p) / (radius**2 * D)
assert simplify(force * diff(radius, s) / h - (mass + h * s**3 * p) / (s**2 * D)) == 0
assert simplify(radius**2 * h**Rational(3, 2) * diff(radius, s) / h**(3*q) - s**2) == 0
print('Checked the scaled interior force, density factor and metric')

outer_scale = eps * A * d**(5*q)
mass_scale = eps * A * d**q
outer_mass = mass / mass_scale
outer_radius = t / outer_scale
outer_D = 1 - 2 * h * outer_mass / outer_radius
outer_density = outer_radius**2 * eps**2 * A**2 * d**Rational(7, 2)
assert simplify(outer_density * mass_scale / outer_scale - t**2) == 0
assert simplify(outer_D - (1 - 2*h*d*mass/t)) == 0
outer_force = (
    outer_mass + h*outer_radius**3*eps**2*A**2*d**Rational(9, 2)*p
) / (outer_radius**2 * outer_D)
assert simplify(outer_force / (d*outer_scale) - (mass + h*d*t**3*p)/(t**2 * outer_D)) == 0
assert simplify(outer_density * d / outer_scale - d**(3*q) * t**2 / (eps*A)) == 0
print('Checked the outer mass equation, metric, force and binding factor')

target_d = h**3 * C**(-4) * w
assert simplify(C * target_d**q / h**(3*q) - w**q) == 0
halo_binding = h**(7*q)*target_d**(3*q)*bo / (A*C)
assert simplify(halo_binding.subs({A:1/g,w:(no*g)**4}) - h**4*no**3*bo*g**4/C**4) == 0
kappa = h*(1+beta)
a = 1/(1-exp(-h*beta))
jacobian = diff(kappa, h)*diff(a,beta) - diff(kappa,beta)*diff(a,h)
assert simplify(jacobian + h*exp(-h*beta) / (1-exp(-h*beta))**2) == 0
print('Checked the number condition, leading halo binding and parameter determinant')
