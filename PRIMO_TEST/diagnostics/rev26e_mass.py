import numpy as np
from pathlib import Path
from collections import defaultdict
import csv

root = Path("PRIMO_TEST/diagnostics")

# --------------------------------------------------
# 1. Load validated geometry
# --------------------------------------------------

geo = np.loadtxt(
    root / "rev26c_geometry.csv",
    delimiter=",",
    skiprows=1
)

faces = np.loadtxt(
    root / "rev26d_internal_faces.csv",
    delimiter=",",
    skiprows=1
)

coords = geo[:,1:3]
area2D = geo[:,3]
volume_exact = geo[:,4]
volume_nodal = geo[:,5]

npoint = len(geo)

i = faces[:,0].astype(int)
j = faces[:,1].astype(int)

N2D = faces[:,2:4]
A_exact = faces[:,4:6]
A_approx = faces[:,6:8]

r = coords[:,1]

# --------------------------------------------------
# 2. Identify high-error faces
# --------------------------------------------------

ref = np.linalg.norm(A_exact,axis=1)

rel = np.divide(
    np.linalg.norm(A_exact-A_approx,axis=1),
    ref,
    out=np.zeros_like(ref),
    where=ref>1e-30
)

axis_i = np.abs(r[i]) < 1e-12
axis_j = np.abs(r[j]) < 1e-12

both_axis = axis_i & axis_j
one_axis = axis_i ^ axis_j
high_error = rel > 0.5

print("========== FACE ERROR LOCATION ==========")

print("Faces with both nodes on axis:",
      both_axis.sum())

print("Faces with one node on axis:",
      one_axis.sum())

print("High-error faces (>50%):",
      high_error.sum())

print("High-error faces both on axis:",
      np.sum(high_error & both_axis))

print("High-error faces one node on axis:",
      np.sum(high_error & one_axis))

print("High-error faces away from axis:",
      np.sum(high_error & ~axis_i & ~axis_j))

# --------------------------------------------------
# 3. Read VTK
# --------------------------------------------------

def read_vtk(filename):

    t = Path(filename).read_text().split()

    k = t.index("POINTS")
    n = int(t[k+1])

    xyz = np.array(
        t[k+3:k+3+3*n],dtype=float
    ).reshape(n,3)

    fields = {}
    k = t.index("POINT_DATA")+2

    while k < len(t):

        if t[k] == "SCALARS":

            name = t[k+1]
            j = k+3

            if t[j] != "LOOKUP_TABLE":
                j += 1

            j += 2

            fields[name] = np.array(
                t[j:j+n],dtype=float
            )

            k = j+n

        elif t[k] == "VECTORS":

            name = t[k+1]
            j = k+3

            fields[name] = np.array(
                t[j:j+3*n],dtype=float
            ).reshape(n,3)

            k = j+3*n

        elif t[k] == "CELL_DATA":
            break

        else:
            k += 1

    return xyz,fields

# --------------------------------------------------
# 4. Boundary faces
# --------------------------------------------------

boundary = []

with open(root / "rev26d_boundary_faces.csv") as f:

    for row in csv.DictReader(f):

        boundary.append((
            row["Marker"],
            int(row["PointID"]),
            np.array([
                float(row["AzExact"]),
                float(row["ArExact"])
            ])
        ))

# --------------------------------------------------
# 5. Compare CFD solutions
# --------------------------------------------------

cases = {
    "REV24C": "vol_rev24c_cfl01.vtk",
    "REV25A": "vol_rev25a_cfl05.vtk",
    "REV25B": "vol_rev25b_cfl05.vtk"
}

for rev, filename in cases.items():

    xyz,f = read_vtk(
        "PRIMO_TEST/vtk/" + filename
    )

    assert len(xyz) == npoint

    assert np.allclose(
        xyz[:,:2],coords,
        rtol=0,atol=1e-7
    )

    rho = sum(
        f[f"Density_{s}"] for s in range(3)
    )

    velocity = f["Velocity"][:,:2]

    momentum = rho[:,None]*velocity

    assert np.all(np.isfinite(momentum))

    momentum_face = (
        0.5*(momentum[i]+momentum[j])
    )

    # Internal fluxes [kg/s]

    flux_exact = np.einsum(
        "ij,ij->i",momentum_face,A_exact
    )

    flux_approx = np.einsum(
        "ij,ij->i",momentum_face,A_approx
    )

    flux2D = np.einsum(
        "ij,ij->i",momentum_face,N2D
    )

    # Assemble conservative internal residuals

    R_exact = np.zeros(npoint)
    R_approx = np.zeros(npoint)

    np.add.at(R_exact,i,flux_exact)
    np.add.at(R_exact,j,-flux_exact)

    np.add.at(R_approx,i,flux_approx)
    np.add.at(R_approx,j,-flux_approx)

    print("\n==========",rev,"==========")

    print("Physical gas mass [mg]:",
          1e6*np.dot(rho,volume_exact))

    print("Nodal gas mass [mg]:",
          1e6*np.dot(rho,volume_nodal))

    print("\n========== INTERNAL FLUX ==========")

    print("Exact internal closure [g/s]:",
          1000*R_exact.sum())

    print("Approx internal closure [g/s]:",
          1000*R_approx.sum())

    delta_flux = flux_exact-flux_approx

    print("Sum absolute face differences [g/s]:",
          1000*np.abs(delta_flux).sum())

    print("Max face difference [g/s]:",
          1000*np.abs(delta_flux).max())

    print("Axis-axis face differences [g/s]:",
          1000*np.abs(delta_flux[both_axis]).sum())

    print("L1 nodal residual difference [g/s]:",
          1000*np.abs(R_exact-R_approx).sum())

    # Reproduce original weighted 2D diagnostic
    # with central physical flux, not MSW flux.

    weight = 2*np.pi*r

    weighted_conv = np.sum(
        (weight[i]-weight[j])*flux2D
    )

    off_axis = np.abs(r)>1e-12

    source_geo = np.sum(
        2*np.pi*momentum[off_axis,1]
        *area2D[off_axis]
    )

    print("\n========== ORIGINAL FORMULATION ==========")

    print("Weighted central convection [g/s]:",
          1000*weighted_conv)

    print("Weighted geometric source [g/s]:",
          1000*source_geo)

    print("Central geometric defect [g/s]:",
          1000*(weighted_conv+source_geo))

    # Physical boundary fluxes
    # Outward normal convention

    marker_flux = defaultdict(float)
    marker_positive = defaultdict(float)
    marker_negative = defaultdict(float)

    for tag,node,A in boundary:

        flux = np.dot(momentum[node],A)

        marker_flux[tag] += flux

        marker_positive[tag] += max(flux,0)
        marker_negative[tag] += min(flux,0)

        R_exact[node] += flux
        R_approx[node] += flux

    print("\n========== BOUNDARY MASS FLOW ==========")

    for tag,flux in marker_flux.items():

        print(
            f"{tag:20s}"
            f" Net={1000*flux:12.6f}"
            f" Out={1000*marker_positive[tag]:12.6f}"
            f" In={1000*marker_negative[tag]:12.6f}"
            " [g/s]"
        )

    net_boundary = sum(marker_flux.values())

    print("\nNet boundary flow [g/s]:",
          1000*net_boundary)

    print("Global conservative residual [g/s]:",
          1000*R_exact.sum())

    print("Global closure error [g/s]:",
          1000*(R_exact.sum()-net_boundary))

    # Local residual comparison

    np.savetxt(
        root / f"rev26e_{rev.lower()}_residual.csv",
        np.column_stack([
            np.arange(npoint),
            coords,
            R_exact,
            R_approx,
            R_exact-R_approx
        ]),
        delimiter=",",
        header=(
            "PointID,z,r,"
            "ResidualExact_kg_s,"
            "ResidualApprox_kg_s,"
            "Difference_kg_s"
        ),
        comments=""
    )

print("\nREV26E COMPLETED SUCCESSFULLY")

