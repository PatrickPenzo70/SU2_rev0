import numpy as np
from pathlib import Path

mesh = Path("PRIMO_TEST/Nozzle_rev15.su2")
lines = mesh.read_text().splitlines()

def section(name):
    for i, line in enumerate(lines):
        if line.strip().startswith(name + "="):
            return i + 1, int(line.split("=")[1].split()[0])
    raise RuntimeError("Missing section: " + name)

# --------------------------------------------------
# 1. Read SU2 mesh
# --------------------------------------------------

start, nelem = section("NELEM")
elements = []

for line in lines[start:start + nelem]:
    values = list(map(int, line.split()))

    if values[0] != 5:
        raise RuntimeError("Non-triangular element detected")

    elements.append(values[1:4])

start, npoint = section("NPOIN")

coords = np.array([
    list(map(float, line.split()[:2]))
    for line in lines[start:start + npoint]
])

elements = np.array(elements, dtype=int)

z = coords[:, 0]
r = coords[:, 1]

assert np.min(r) >= -1.0e-12
assert elements.min() >= 0
assert elements.max() < npoint

# --------------------------------------------------
# 2. Allocate geometric quantities
# --------------------------------------------------

area2D = np.zeros(npoint)
volume_exact = np.zeros(npoint)

domain_volume_direct = 0.0
domain_area_direct = 0.0

def triangle_area(a, b, c):
    ab = b - a
    ac = c - a

    return 0.5 * abs(
        ab[0]*ac[1] - ab[1]*ac[0]
    )

# --------------------------------------------------
# 3. Reconstruct SU2 median dual volumes
# --------------------------------------------------

for tri in elements:

    p = coords[tri]
    C = np.mean(p, axis=0)

    A = triangle_area(p[0], p[1], p[2])

    domain_area_direct += A

    domain_volume_direct += (
        2.0*np.pi*A*C[1]
    )

    for a, b in [(0,1), (1,2), (2,0)]:

        M = 0.5*(p[a] + p[b])

        for k in (a, b):

            i = tri[k]

            A_sub = triangle_area(p[k], M, C)

            r_sub = (
                p[k,1] + M[1] + C[1]
            ) / 3.0

            area2D[i] += A_sub

            volume_exact[i] += (
                2.0*np.pi*A_sub*r_sub
            )

# --------------------------------------------------
# 4. Original nodal approximation
# --------------------------------------------------

volume_nodal = 2.0*np.pi*r*area2D

assert np.all(area2D > 0.0)
assert np.all(volume_exact > 0.0)

r_eff = volume_exact / (2.0*np.pi*area2D)

error = volume_nodal - volume_exact

error_rel = error / volume_exact

axis = np.abs(r) < 1.0e-12
off_axis = ~axis

V_exact = volume_exact.sum()
V_nodal = volume_nodal.sum()

# --------------------------------------------------
# 5. Validation
# --------------------------------------------------

area_closure = abs(
    area2D.sum() - domain_area_direct
) / domain_area_direct

volume_closure = abs(
    V_exact - domain_volume_direct
) / domain_volume_direct

assert area_closure < 1.0e-10
assert volume_closure < 1.0e-10

# --------------------------------------------------
# 6. Report
# --------------------------------------------------

print("\n========== REV26C GEOMETRY ==========")

print("Nodes:", npoint)
print("Triangles:", nelem)
print("Axis nodes:", axis.sum())

print("z_min [m]:", z.min())
print("z_max [m]:", z.max())
print("r_max [m]:", r.max())

print("\n========== DOMAIN AREA ==========")

print("Area direct [m2]:", domain_area_direct)
print("Area dual [m2]:", area2D.sum())
print("Area closure:", area_closure)

print("\n========== PHYSICAL VOLUME ==========")

print("Volume direct [m3]:", domain_volume_direct)
print("Volume exact [m3]:", V_exact)
print("Volume nodal [m3]:", V_nodal)
print("Volume closure:", volume_closure)

print("Global signed error [%]:",
      100.0*(V_nodal-V_exact)/V_exact)

print("Global absolute error [%]:",
      100.0*np.abs(error).sum()/V_exact)

print("\n========== AXIS CONTROL VOLUMES ==========")

print("Axis exact volume [m3]:",
      volume_exact[axis].sum())

print("Axis nodal volume [m3]:",
      volume_nodal[axis].sum())

print("Axis fraction of domain [%]:",
      100.0*volume_exact[axis].sum()/V_exact)

print("Axis effective radius min [mm]:",
      1000.0*r_eff[axis].min())

print("Axis effective radius max [mm]:",
      1000.0*r_eff[axis].max())

print("\n========== LOCAL GEOMETRIC ERROR ==========")

print("Off-axis min error [%]:",
      100.0*error_rel[off_axis].min())

print("Off-axis max error [%]:",
      100.0*error_rel[off_axis].max())

for threshold in [1, 5, 10, 25, 50]:

    count = np.count_nonzero(
        np.abs(error_rel[off_axis])
        > threshold/100.0
    )

    print(f"Off-axis nodes error > {threshold}%: {count}")

print("\n========== EXPORT ==========")

data = np.column_stack([
    np.arange(npoint),
    z,
    r,
    area2D,
    volume_exact,
    volume_nodal,
    r_eff,
    100.0*error_rel
])

output = Path(
    "PRIMO_TEST/diagnostics/rev26c_geometry.csv"
)

np.savetxt(
    output,
    data,
    delimiter=",",
    header=(
        "PointID,z_m,r_m,Area2D_m2,"
        "VolumeExact_m3,VolumeNodal_m3,"
        "EffectiveRadius_m,Error_pct"
    ),
    comments="",
    fmt=["%d"] + ["%.16e"]*7
)

print("Saved:", output)
print("\nREV26C COMPLETED SUCCESSFULLY")

