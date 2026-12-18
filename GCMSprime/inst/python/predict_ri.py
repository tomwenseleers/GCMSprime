"""CPU inference for the GCMSprime PubChem RI ensemble and phase transfers.

The input, output and model are local files. The process does not import training
code, deserialize pickles, send structures elsewhere or download anything.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

# These are small, batched products. Avoid spinning up a BLAS thread pool per call.
for variable in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

try:
    import numpy as np
    import rdkit
    from rdkit import Chem, RDLogger
    from rdkit.Chem import (
        Descriptors as DS,
        rdFingerprintGenerator as fg,
        rdMolDescriptors as RD,
    )
except ImportError:
    raise SystemExit(
        "Install NumPy and RDKit with setupRI() or select a suitable Python interpreter."
    )

RDLogger.DisableLog("rdApp.*")
MODEL_SHA256 = "adc3145e07986a69766341c2c79a2126e770536a6fbeb860efb31c1cd2b62dbb"
MODEL_NAME = "GCMSprime-PubChem-v1"
PHASES = ("DB1", "DB5", "DBWAX")
Z = (5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53)
EXTRA = (
    ["Z" + str(z) for z in Z]
    + ["d" + str(i) for i in range(1, 6)]
    + [
        "H",
        "H_per_heavy",
        "OH",
        "NH",
        "C_ar",
        "Cquat",
        "Ctert",
        "Cpri",
        "Csec",
        "Cunsat",
        "branch",
        "diam",
        "mean_distance",
        "eccentricity",
        "diam_frac",
        "sum_inv_dist",
        "nHeteropairs",
        "dHetero_min",
        "dHetero_avg",
        "formal",
        "absFormal",
        "longest_polar",
        "satRingAtoms",
        "ringAtoms",
        "bridgeAtom",
        "n_hba_hbd_path3_6",
        "rotor_frac",
    ]
)
fp = fg.GetMorganGenerator(radius=2, fpSize=4096, includeChirality=False)
fp2 = fg.GetAtomPairGenerator(fpSize=2048, maxDistance=18, includeChirality=False)
fp3 = fg.GetRDKitFPGenerator(minPath=1, maxPath=6, fpSize=2048, numBitsPerFeature=1)


def load_parameters(path):
    if path.stat().st_size != 72333690:
        raise ValueError("Unexpected RI model file size. Check the download.")
    with path.open("rb") as stream:
        if hashlib.sha256(stream.read()).hexdigest() != MODEL_SHA256:
            raise ValueError("RI model SHA-256 mismatch. Check the download.")
        stream.seek(0)
        with np.load(stream, allow_pickle=False) as archive:
            arrays = dict(archive)
    meta = json.loads(str(arrays.pop("specification")))
    if (
        meta["version"] != MODEL_NAME
        or tuple(meta["phases"]) != PHASES
        or len(arrays) != meta["arrays"]
    ):
        raise ValueError("This RI model version is incompatible with GCMSprime.")
    descriptors = dict(DS.descList)
    names = meta["features"][: -len(EXTRA)]
    if not set(names).issubset(descriptors) or meta["features"] != names + EXTRA:
        raise ValueError(
            "RDKit descriptor mismatch. Use the versions installed by setupRI()."
        )
    return arrays, meta, [(name, descriptors[name]) for name in names]


def structure(s, i):
    # Reject SMILES names and extensions, including text after whitespace.
    try:
        if not s and not i:
            return None, "empty structure"
        if len(s) > 4096 or len(i) > 8192:
            return None, "outside size range"
        if (
            any(c.isspace() for c in s + i)
            or "|" in s
            or (i and not i.startswith("InChI="))
        ):
            return None, "parse failed"
        a = Chem.MolFromSmiles(s) if s else None
        b = Chem.MolFromInchi(i) if i else None
        if (s and not a) or (i and not b):
            return None, "parse failed"
        if a and b and Chem.MolToInchiKey(a) != Chem.MolToInchiKey(b):
            return None, "structure conflict"
        m = a if a else b
        if len(Chem.GetMolFrags(m)) != 1:
            return None, "disconnected"
        if not 2 <= m.GetNumHeavyAtoms() <= 100:
            return None, "outside size range"
        nums = {x.GetAtomicNum() for x in m.GetAtoms()}
        if 6 not in nums or not nums.issubset(Z):
            return None, "unsupported elements"
        if any(x.GetNumRadicalElectrons() for x in m.GetAtoms()):
            return None, "radical"
        if any(x.GetIsotope() for x in m.GetAtoms()):
            return None, "isotopic label"
        k = Chem.MolToInchiKey(m)
        if not k:
            return None, "no InChIKey"
        sm = Chem.MolToSmiles(m)
        return dict(
            inchikey=k,
            smiles=sm,
            formula=RD.CalcMolFormula(m),
            heavy=m.GetNumHeavyAtoms(),
            charges=sum(abs(x.GetFormalCharge()) for x in m.GetAtoms()),
        ), "estimated"
    except (ValueError, RuntimeError, OverflowError):
        return None, "structure processing failed"


def feature(s, funcs):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError("Invalid input row")
    atoms = list(m.GetAtoms())
    n = len(atoms)
    z = np.array([a.GetAtomicNum() for a in atoms])
    d = np.array([a.GetDegree() for a in atoms])
    h = np.array([a.GetTotalNumHs() for a in atoms])
    c = np.array([a.GetFormalCharge() for a in atoms])
    ar = np.array([a.GetIsAromatic() for a in atoms])
    r = np.array([a.IsInRing() for a in atoms])
    dist = Chem.GetDistanceMatrix(m)
    polar = np.flatnonzero(np.isin(z, [7, 8, 15, 16]))
    pd = dist[tuple(polar[x] for x in np.triu_indices(len(polar), 1))]
    maxpd = dist[polar, :].max() if len(polar) else 0
    shortest, meanp = (pd.min(), pd.mean()) if pd.size else (0, 0)
    y = z == 6
    cb = (d + h == 4) & y
    inv = np.sum(1 / np.maximum(dist, 1)) - n
    extra = (
        [(z == q).sum() for q in Z]
        + [(d == i).sum() for i in range(1, 6)]
        + [
            h.sum(),
            h.mean(),
            h[z == 8].sum(),
            h[z == 7].sum(),
            (ar & y).sum(),
            ((d == 4) & cb).sum(),
            ((d == 3) & cb).sum(),
            ((d == 1) & cb).sum(),
            ((d == 2) & cb).sum(),
            (y & ~cb).sum(),
            np.maximum(d - 2, 0).sum(),
            dist.max(),
            dist.mean(),
            dist.max(1).mean(),
            dist.max() / n,
            inv / n,
            len(pd),
            shortest,
            meanp,
            c.sum(),
            abs(c).sum(),
            maxpd,
            (r & ~ar).sum(),
            r.sum(),
            (r & (d >= 3)).sum(),
            ((pd >= 3) & (pd <= 6)).sum(),
            RD.CalcNumRotatableBonds(m) / n,
        ]
    )
    ds = []
    for _, func in funcs:
        try:
            ds.append(float(func(m)))
        except (ArithmeticError, RuntimeError, ValueError):
            ds.append(np.nan)
    desc = np.array(ds + extra, dtype=np.float32)
    desc[~np.isfinite(desc)] = np.nan
    counts = np.minimum(
        np.concatenate([g.GetCountFingerprintAsNumPy(m) for g in (fp, fp2, fp3)]), 255
    ).astype("uint8")
    return desc, counts


# Graph features use the original float16 rounding, followed by float32 inference.
elements = [6, 7, 8, 9, 14, 15, 16, 17, 35, 53, 5, 33, 34, 1]


def graph(s):
    m = Chem.MolFromSmiles(s)
    n = m.GetNumAtoms()
    aa = list(m.GetAtoms())
    xx = []
    f = np.array(RD._CalcCrippenContribs(m))
    p = RD._CalcTPSAContribs(m, includeSandP=True)
    mr = RD._CalcLabuteASAContribs(m)[0]
    dist = Chem.GetDistanceMatrix(m)
    adj = np.minimum(dist, 8).astype("uint8") + 4
    np.fill_diagonal(adj, 0)
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        edge = {1: 1, 2: 2, 3: 3, 1.5: 4}.get(b.GetBondTypeAsDouble(), 1)
        if b.GetIsConjugated() and edge == 1:
            edge = 5
        adj[i, j] = adj[j, i] = edge
    outer = dist.max(axis=1)
    for i, a in enumerate(aa):
        z = a.GetAtomicNum()
        d = a.GetDegree()
        h = a.GetTotalNumHs()
        c = a.GetFormalCharge()
        hbd = z in [7, 8, 16] and h > 0
        bs = [b.GetBondTypeAsDouble() for b in a.GetBonds()]
        ns = [q.GetAtomicNum() for q in a.GetNeighbors()]
        cc = sum(x == 6 for x in ns)
        features = (
            [z == q for q in elements]
            + [z not in elements]
            + [d == k for k in range(1, 6)]
            + [h == k for k in range(5)]
            + [int(a.GetHybridization()) == k for k in range(1, 7)]
            + [c == i for i in [-2, -1, 0, 1, 2]]
            + [a.GetIsAromatic(), a.IsInRing(), hbd]
            + [a.IsInRingSize(r) for r in range(3, 9)]
            + [any(b.GetIsConjugated() for b in a.GetBonds())]
            + [bs.count(q) / 3 for q in [1, 2, 3, 1.5]]
            + [ns.count(q) / 3 for q in [6, 7, 8, 9, 14, 16, 17]]
            + [cc == k for k in range(5)]
            + [
                h / 4,
                d / 4,
                f[i, 0],
                f[i, 1] / 4,
                p[i] / 20,
                mr[i] / 8,
                (outer[i] + 1) / (n + 1),
                dist[i].mean() / n,
                len([x for x in ns if x != 6]) / 3,
                a.GetNumRadicalElectrons(),
                a.GetTotalValence() / 4,
                z / 30,
                a.GetMass() / 50,
            ]
        )
        xx.append(features)
    x = np.array(xx, dtype=np.float16)
    if not np.isfinite(x).all():
        raise ValueError("Non-finite graph features.")
    return x, adj


def scale_descriptors(x, params, prefix, clip=12):
    z = (x - params[prefix + ".center"]) / params[prefix + ".sd"]
    return np.nan_to_num(z).clip(-clip, clip)


def affine(x, weights, name):
    return x @ weights[name + ".weight"].T + weights[name + ".bias"]


def silu(x):
    return x / (1 + np.exp(-x.clip(-80, 80)))


def layer_norm(x, w, name):
    y = x - x.mean(axis=-1, keepdims=True)
    y /= np.sqrt((y * y).mean(axis=-1, keepdims=True) + 1e-5)
    return y * w[name + ".weight"] + w[name + ".bias"]


def shared_heads(x):
    return np.stack((x[:, 1] + 0.5 * x[:, 0], x[:, 1], x[:, 2] + 0.5 * x[:, 1]), axis=1)


def dense_model(z, fingerprint, baseline, params, name, cfg):
    h = silu(affine(z, params, name + ".gz.0"))
    if cfg["kind"] != "desc":
        cols = {
            "morgan": slice(0, 4096),
            "path": slice(4096, 8192),
            "both": slice(0, 8192),
        }
        counts = fingerprint[:, cols[cfg["kind"]]].astype(np.float32)
        v = np.sqrt(counts) if cfg["mode"] == "sqrt" else np.minimum(counts, 15)
        h = np.concatenate((h, silu(affine(v, params, name + ".gf.0"))), axis=1)
    for k in ("0", "3"):
        h = silu(affine(h, params, name + ".mlp." + k))
    h = affine(h, params, name + ".mlp.6")
    if cfg["shared"]:
        h = shared_heads(h)
    return baseline + params[name + ".sc"] * h


def attention(x, edges, mask, params, prefix, heads):
    n, m, width = x.shape
    projection = x @ params[prefix + ".proj.weight"].T
    q, k, v = projection.reshape(n, m, 3, heads, width // heads).transpose(
        2, 0, 3, 1, 4
    )
    bias = params[prefix + ".bias.weight"][edges].transpose(0, 3, 1, 2)
    logits = (q @ k.swapaxes(-1, -2)) * ((width // heads) ** -0.5) + bias
    logits = np.where(mask[:, None, None, :], logits, -1e4)
    p = np.exp(logits - logits.max(axis=-1, keepdims=True))
    p /= p.sum(axis=-1, keepdims=True)
    return (p @ v).transpose(0, 2, 1, 3).reshape(n, m, width)


def graph_batch(data):
    lengths = np.array([len(atoms) for atoms, _ in data])
    width = int(lengths.max())
    atoms = np.zeros((len(data), width, data[0][0].shape[1]), np.float32)
    edges = np.zeros((len(data), width, width), np.uint8)
    for j, (aa, ee) in enumerate(data):
        atoms[j, : len(aa)] = aa
        edges[j, : len(aa), : len(aa)] = ee
    mask = np.arange(width)[None, :] < lengths[:, None]
    return atoms, edges, mask


def graph_model(batch, descriptors, params, name, cfg):
    atoms, edges, mask = batch
    init = "graph_initial_" + cfg["kind"]
    columns = params[init + ".j"]
    z = scale_descriptors(descriptors[:, columns], params, init, 20)
    coef = params[init + ".coef"]
    initial = (z @ coef[1:] + coef[0]).astype(np.float32)
    h = affine(atoms, params, name + ".emb")
    adj = ((edges > 0) & (edges <= 5)).astype(np.float32)
    bond = params[name + ".bondweights"][edges]
    for i in range(cfg["depth"]):
        layer = name + ".layers." + str(i)
        q = layer_norm(h, params, layer + ".norm")
        parts = [q, adj @ q, bond @ q]
        if cfg["heads"] and i % 2:
            parts.append(attention(q, edges, mask, params, layer, cfg["heads"]))
        h1 = silu(affine(np.concatenate(parts, axis=2), params, layer + ".update.0"))
        h += 0.5 * affine(h1, params, layer + ".update.3")
    q = layer_norm(h, params, name + ".norm")
    keep = mask[:, :, None]

    def readout(u, layer):
        prefix = name + "." + layer
        return affine(silu(affine(u, params, prefix + ".0")), params, prefix + ".2")

    out = 4 * readout((q * keep).sum(axis=1) / 12, "pool")
    if cfg["local"]:
        out += (readout(q, "read") * keep).sum(axis=1)
    return initial + params[name + ".sc"] * shared_heads(out)


def tree_model(x, params, prefix):
    # All four regressors use symmetric depth-six trees. A missing value
    # follows the false branch. Split 0 is the least significant leaf bit.
    indexes = params[prefix + ".index"]
    borders = params[prefix + ".border"]
    leaf = np.zeros((len(x), len(indexes)), np.uint8)
    for j in range(indexes.shape[1]):
        leaf |= (x[:, indexes[:, j]] > borders[:, j]).astype(np.uint8) << j
    values = params[prefix + ".leaves"][np.arange(len(indexes)), leaf]
    return values.sum(axis=1) + params[prefix + ".bias"]


def transfer(x, fp_counts, db5, phase, network_delta, params, spec):
    name = "delta_" + phase
    z = scale_descriptors(x, params, name)
    coef = params[name + ".coef"]
    ridge = np.column_stack((z, (db5 - 1700) / 700)) @ coef[1:] + coef[0]
    # Descriptor 4 is ExactMolWt in the saved descriptor order.
    features = np.column_stack(
        (x, db5, db5 / np.maximum(x[:, 4], 1), fp_counts[:, params[name + ".cols"]])
    ).astype(np.float32)
    raw = {
        "offset": db5 + params[name + ".med"],
        "ridge": db5 + ridge,
        "direct": db5 + tree_model(features, params, name + "_direct"),
        "residual": db5 + tree_model(features, params, name + "_residual") + ridge,
        "network_difference": db5 + network_delta,
    }
    return np.column_stack([raw[t] for t in spec["tags"]]) @ np.array(spec["w"])


def infer(data, params, meta):
    desc = np.stack([r[0] for r in data])
    counts = np.stack([r[1] for r in data])
    graphs = graph_batch([r[2] for r in data])
    z = scale_descriptors(desc, params, "base")
    coef = params["base.b"]
    baseline = z @ coef[1:] + coef[0]
    predictions = []
    for learner in meta["learners"]:
        cfg = meta["config"][learner]
        if learner.startswith("nn_"):
            value = dense_model(z, counts, baseline, params, learner, cfg)
        else:
            value = graph_model(graphs, desc, params, learner, cfg)
        predictions.append(value)
    return np.stack(predictions, axis=2), desc, counts


def estimates(data, db5, origins, mode, phases, model):
    params, meta, _ = model
    tensor, x, counts = infer(data, params, meta)
    values = {}
    intervals = {}
    methods = {}
    for j, phase in enumerate(PHASES):
        spec = meta["estimates"][phase]
        learners = tensor[:, j, :]
        values[phase] = learners @ np.array(spec["w"])
        intervals[phase] = (spec["floor"] + learners.std(axis=1)) * spec["q95"]
        methods[phase] = np.full(len(data), "direct", dtype=object)
    known = np.isfinite(db5)
    use = known.copy()
    if mode == "transfer":
        use[:] = True
    if mode != "direct" and use.any():
        b = np.where(known, db5, values["DB5"])
        measured = known & (origins == "experimental")
        route = np.where(measured, "measured_DB5", "predicted_DB5")
        route[known & (origins == "unknown")] = "unknown_DB5"
        mean5 = tensor[:, 1, :].mean(axis=1)
        for phase in ("DB1", "DBWAX"):
            if phase not in phases:
                continue
            spec = meta["transfer"][phase]
            delta = values[phase] - mean5
            values[phase][use] = transfer(
                x[use], counts[use], b[use], phase, delta[use], params, spec
            )
            methods[phase][use] = route[use]
            # Transfer calibration assumes a measurement. It cannot cover
            # uncertainty in a predicted starting point.
            intervals[phase][use] = np.where(measured[use], spec["q95"], np.nan)
    return values, intervals, methods


def predict_batch(rows, mode, phases, model):
    result = []
    features = []
    indices = []
    supplied = []
    origins = []
    funcs = model[2]
    for i, r in enumerate(rows):
        entry, state = structure(r["smiles"].strip(), r["inchi"].strip())
        record = {"row": r["row"], "status": state}
        result.append(record)
        if entry is None:
            continue
        record.update(
            {
                field: entry[field]
                for field in ("inchikey", "formula", "heavy", "charges")
            }
        )
        try:
            d, c = feature(entry["smiles"], funcs)
            g = graph(entry["smiles"])
        except (ArithmeticError, RuntimeError, ValueError):
            record["status"] = "feature calculation failed"
            continue
        indices.append(i)
        features.append((d, c, g))
        supplied.append(float(r["DB5"]) if r["DB5"] else np.nan)
        origins.append(r.get("DB5_origin") or "unknown")
    if features:
        values, intervals, methods = estimates(
            features, np.array(supplied), np.array(origins), mode, phases, model
        )
        for j, i in enumerate(indices):
            r = result[i]
            if r["charges"]:
                r["status"] = "inspect formal charges"
            for phase in phases:
                point = values[phase][j]
                half = intervals[phase][j]
                if not np.isfinite(point) or point <= 0:
                    r["status"] = "outside prediction range"
                    continue
                r[phase + "_pred"] = round(float(point), 5)
                r[phase + "_method"] = methods[phase][j]
                if np.isfinite(half):
                    r[phase + "_half95"] = round(float(half), 5)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--method", choices=("auto", "direct", "transfer"), default="auto"
    )
    parser.add_argument("--phase", choices=PHASES, nargs="+", default=PHASES)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if rdkit.__version__ != "2024.09.6" or np.__version__ != "1.26.4":
        raise SystemExit(
            "Use RDKit 2024.09.6 and NumPy 1.26.4 for reproducible RI predictions. See setupRI()."
        )
    if args.check and not args.model:
        return
    if not args.model:
        parser.error("Specify the model path.")
    model = load_parameters(args.model)
    if args.check:
        probe = [dict(row=1, smiles="CCCCCCCC", inchi="", DB5="800")]
        result = predict_batch(probe, "auto", PHASES, model)[0]
        if not all(abs(result.get(p + "_pred", 0) - 800) < 70 for p in PHASES):
            raise SystemExit("The RI model failed its n-octane check.")
        print(
            MODEL_NAME,
            "verified with Python",
            sys.version.split()[0],
            "RDKit",
            rdkit.__version__,
            "and NumPy",
            np.__version__,
        )
        return
    if not args.input or not args.output:
        parser.error("Specify input and output files.")
    columns = ["row", "status", "inchikey", "formula", "heavy", "charges"]
    for phase in args.phase:
        columns.extend(phase + s for s in ("_pred", "_method", "_half95"))
    with (
        args.input.open(encoding="utf-8-sig", newline="") as src,
        args.output.open("x", encoding="utf-8", newline="") as dest,
    ):
        writer = csv.DictWriter(dest, fieldnames=columns)
        writer.writeheader()
        batch = []
        for row in csv.DictReader(src):
            batch.append(row)
            if len(batch) == 96:
                writer.writerows(predict_batch(batch, args.method, args.phase, model))
                batch = []
        if batch:
            writer.writerows(predict_batch(batch, args.method, args.phase, model))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))
