import numpy as np
from pathlib import Path
from collections import defaultdict

root = Path("PRIMO_TEST/diagnostics")

mesh = Path("PRIMO_TEST/Nozzle_rev15.su2")
lines = mesh.read_text().splitlines()

def section(name):
    for i, line in enumerate(lines):
        if line.strip().startswith(name + "="):
            return i+1, int(line.split("=")[1].split()[0])
    raise RuntimeError("Missing section: " + name)

# --------------------------------------------------
# 1. Mesh
# --------------------------------------------------

start, nelem = section("NELEM")

elements = []

for line in lines[start:start+nelem]:
    v = list(map(int, line.split()))
    assert v[0] == 5
    elements.append(v[1:4])

elements = np.array(elements, dtype=int)

start, npoint = section("NPOIN")

coords = np.array([
    list(map(float, line.split()[:2]))
    for line in lines[start:start+npoint]
])

r = coords[:,1]

geo = np.loadtxt(
    root / "rev26c_geometry.csv",
    delimiter=",",
    skiprows=1
)

assert len(geo) == npoint
assert np.allclose(geo[:,1:3], coords)

area2D = geo[:,3]
volume_exact = geo[:,4]

# --------------------------------------------------
# 2. Internal dual faces
# --------------------------------------------------

faces2D = defaultdict(lambda: np.zeros(2))
facesAXI = defaultdict(lambda: np.zeros(2))
edge_count = defaultdict(int)

for tri in elements:

    C = coords[tri].mean(axis=0)

    for a,b in [(0,1),(1,2),(2,0)]:

        i,j = sorted((tri[a],tri[b]))

        Pi = coords[i]
        Pj = coords[j]

        M = 0.5*(Pi+Pj)

        d = C-M

        N = np.array([d[1],-d[0]])

        # Orient normal from i to j
        if np.dot(N,Pj-Pi) < 0.0:
            N = -N

        r_face = 0.5*(M[1]+C[1])

        key = (i,j)

        faces2D[key] += N

        facesAXI[key] += (
            2.0*np.pi*r_face*N
        )

        edge_count[key] += 1

# --------------------------------------------------
# 3. Geometric closure: internal faces
# --------------------------------------------------

closure2D = np.zeros((npoint,2))
closureAXI = np.zeros((npoint,2))

face_errors = []
face_reference = []
face_rows = []

for (i,j), N in faces2D.items():

    A = facesAXI[(i,j)]

    A_approx = (
        2.0*np.pi*0.5*(r[i]+r[j])*N
    )

    closure2D[i] += N
    closure2D[j] -= N

    closureAXI[i] += A
    closureAXI[j] -= A

    err = np.linalg.norm(A_approx-A)
    ref = np.linalg.norm(A)

    face_errors.append(err)
    face_reference.append(ref)

    face_rows.append([
        i,j,N[0],N[1],
        A[0],A[1],
        A_approx[0],A_approx[1]
    ])

# --------------------------------------------------
# 4. Boundary dual faces
# --------------------------------------------------

start, nmarker = section("NMARK")

boundary_rows = []
boundary_keys = set()

k = start

for marker in range(nmarker):

    tag = lines[k].split("=")[1].strip()
    k += 1

    nb = int(lines[k].split("=")[1])
    k += 1

    total_area = 0.0
    vector_area = np.zeros(2)

    for line in lines[k:k+nb]:

        v = list(map(int,line.split()))

        assert v[0] == 3

        i,j = v[1:3]
        key = tuple(sorted((i,j)))

        assert edge_count[key] == 1
        assert key not in boundary_keys

        boundary_keys.add(key)

        Pi = coords[i]
        Pj = coords[j]
        M = 0.5*(Pi+Pj)

        d = Pj-Pi

        N = np.array([d[1],-d[0]])

        # Determine outward orientation
        # using the neighboring triangle.
        adjacent = elements[
            np.any(elements == i,axis=1)
            & np.any(elements == j,axis=1)
        ]

        assert len(adjacent) == 1

        C = coords[adjacent[0]].mean(axis=0)

        if np.dot(N,C-M) > 0.0:
            N = -N

        N_half = 0.5*N

        for node in (i,j):

            r_face = 0.5*(r[node]+M[1])

            A = 2.0*np.pi*r_face*N_half

            closure2D[node] += N_half
            closureAXI[node] += A

            total_area += np.linalg.norm(A)
            vector_area += A

            boundary_rows.append([
                tag,node,A[0],A[1]
            ])

    k += nb

    print(
        f"Marker={tag:20s} "
        f"Area_m2={total_area:.10e} "
        f"Az={vector_area[0]:.10e} "
        f"Ar={vector_area[1]:.10e}"
    )

assert boundary_keys == {
    key for key,count in edge_count.items()
    if count == 1
}

assert all(
    count in (1,2)
    for count in edge_count.values()
)

# --------------------------------------------------
# 5. Closure tests
# --------------------------------------------------

target = np.zeros_like(closureAXI)
target[:,1] = 2.0*np.pi*area2D

errorAXI = closureAXI-target

relativeAXI = (
    np.linalg.norm(errorAXI,axis=1)
    / (2.0*np.pi*area2D)
)

print("\n========== REV26D GEOMETRY ==========")

print("Dual internal faces:",len(faces2D))
print("Boundary primal edges:",len(boundary_keys))

print("\n========== 2D CLOSURE ==========")

print("Max closure [m]:",
      np.linalg.norm(closure2D,axis=1).max())

print("\n========== AXISYMMETRIC CLOSURE ==========")

print("Max axial error [m2]:",
      np.abs(errorAXI[:,0]).max())

print("Max radial error [m2]:",
      np.abs(errorAXI[:,1]).max())

print("Max relative error:",
      relativeAXI.max())

print("RMS relative error:",
      np.sqrt(np.mean(relativeAXI**2)))

# --------------------------------------------------
# 6. Approximate face geometry error
# --------------------------------------------------

err = np.array(face_errors)
ref = np.array(face_reference)

valid = ref > 1.0e-30

rel = err[valid]/ref[valid]

print("\n========== FACE APPROXIMATION ERROR ==========")

print("Global absolute error [%]:",
      100.0*err.sum()/ref.sum())

print("Max local error [%]:",
      100.0*rel.max())

for threshold in [1,5,10,25,50]:

    print(
        f"Faces error > {threshold}%:",
        np.count_nonzero(rel > threshold/100.0)
    )

# --------------------------------------------------
# 7. Export
# --------------------------------------------------

np.savetxt(
    root / "rev26d_internal_faces.csv",
    np.array(face_rows),
    delimiter=",",
    header="i,j,Nz2D,Nr2D,AzExact,ArExact,AzApprox,ArApprox",
    comments=""
)

with open(root / "rev26d_boundary_faces.csv","w") as f:

    f.write("Marker,PointID,AzExact,ArExact\n")

    for tag,node,az,ar in boundary_rows:

        f.write(
            f"{tag},{node},{az:.16e},{ar:.16e}\n"
        )

np.savetxt(
    root / "rev26d_closure.csv",
    np.column_stack([
        np.arange(npoint),
        coords,
        closureAXI,
        target[:,1],
        relativeAXI
    ]),
    delimiter=",",
    header="PointID,z,r,SumAz,SumAr,TargetAr,RelativeError",
    comments=""
)

assert relativeAXI.max() < 1.0e-8

print("\nREV26D COMPLETED SUCCESSFULLY")

