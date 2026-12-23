"""Fixed-correspondence ligand motion in the saved protein C-alpha frame."""
import numpy as np

from .records import require


def describe(doc, sample=None):
    g = doc["topology"]
    atoms, split = g["atoms"], g["split"]
    ids = [i for i in range(split, len(atoms)) if atoms[i]["element"] != "H"]
    require(ids and len({atoms[i]["id"] for i in ids}) == len(ids),
            "Missing or ambiguous ligand heavy atoms.")
    return dict(
        method="proper Kabsch, equal weights, fixed heavy-atom identities in protein CA frame",
        reference="input" if sample is None else "each run at the selected sample",
        sample=sample, heavyAtomIndices=ids, rows=[],
        units="Distances in Å, shortest net rotation in degrees. Zero-based indices. "
              "Row vectors multiply the reference-to-frame matrix on the right. "
              "Total² = translation² + centered². Fit gain = centered² - deformation² in Å².",
        limits="Periodic images may jump. No symmetry permutations, scaling or reflections. "
               "Net changes depend on the reference and do not measure cumulative travel. "
               "A null angle means the orientation fit was non-unique or ill-conditioned.")


def decompose(reference, frames):
    """Fit reference onto every observed frame. Only centered copies are transformed."""
    ref = np.asarray(reference, dtype=np.float64)
    x = np.asarray(frames, dtype=np.float64)
    require(ref.ndim == 2 and ref.shape[1] == 3 and len(ref) and
            x.ndim == 3 and x.shape[1:] == ref.shape and len(x) and
            np.isfinite(ref).all() and np.isfinite(x).all(), "Invalid ligand coordinates.")
    c = ref.mean(axis=0)
    means = x.mean(axis=1)
    a, b = ref-c, x-means[:, None, :]
    delta = means-c
    # Right-handed least squares. An unconstrained SVD can reflect a chiral input.
    u, singular, vt = np.linalg.svd(a.T @ b)
    flip = np.linalg.det(u @ vt) < 0
    u[flip, :, -1] *= -1
    matrix = u @ vt
    require(np.allclose(np.linalg.det(matrix), 1., rtol=0, atol=1e-9), "Invalid ligand rotation.")
    # Planar non-collinear sets determine a rotation. A tied smallest pair
    # after parity correction or a free rotation around a line does not.
    tol = np.maximum(1e-12, singular[:, 0]*1e-7)
    unique = (singular[:, 1] > tol) & (~flip | (singular[:, 1]-singular[:, 2] > tol))
    skew = matrix - matrix.transpose(0, 2, 1)
    sine = np.linalg.norm(skew, axis=(1, 2)) / np.sqrt(8.)
    cosine = (np.trace(matrix, axis1=1, axis2=2)-1.)/2.
    angles = np.degrees(np.arctan2(sine, cosine))

    def ms(v):
        return np.einsum("fij,fij->f", v, v)/len(ref)

    total = ms(x-ref)
    translation = np.einsum("fi,fi->f", delta, delta)
    centered = ms(b-a)
    deformation = ms(b-a @ matrix)
    require(np.allclose(total, translation+centered, rtol=1e-9, atol=1e-8) and
            np.all(deformation <= centered+1e-8), "Inconsistent ligand motion fit.")

    def rounded(values):
        require(np.isfinite(values).all(), "Non-finite motion result.")
        return np.round(values, 8).tolist()

    return dict(translation=rounded(np.sqrt(translation)), delta=rounded(delta),
                rotation=[v if ok else None for v, ok in zip(rounded(angles), unique)],
                matrix=[m if ok else None for m, ok in zip(rounded(matrix), unique)],
                deformation=rounded(np.sqrt(deformation)), centered=rounded(np.sqrt(centered)),
                fitGain=rounded(np.maximum(0., centered-deformation)), total=rounded(np.sqrt(total)),
                referenceCenter=rounded(c))


def append(report, doc, xyz):
    """Read a run in topology order. Store the reference for the display-only overlays."""
    sample = report["sample"]
    require(sample is None or type(sample) is int and 0 <= sample < len(xyz),
            "Reference sample outside the recorded grid.")
    ref = np.asarray(doc["xyz"] if sample is None else xyz[sample], dtype=np.float64)
    ids = report["heavyAtomIndices"]
    row = decompose(ref[ids], xyz[:, ids])
    row["referenceXYZ"] = np.round(ref[doc["topology"]["split"]:], 8).tolist()
    report["rows"].append(row)
