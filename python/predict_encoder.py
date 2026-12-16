"""Score prepared queries with a saved LINCS encoder.

The model architecture is shared with encoder.py. Centroid, maximum-neighbor,
logistic-regression and optional bagging modes preserve the transferred methods.
Input/model/output paths are required; the R pipeline supplies canonical paths.
"""

import argparse, os, json, csv
import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Optional
import torch
import torch.nn as nn
from encoder import MLPEncoder
import torch.nn.functional as F

# --------------------------
# Encoder (same architecture as training)
# --------------------------

def l2_normalize(a: np.ndarray) -> np.ndarray:
    """Normalize each row vector to unit length with a small numerical stabilizer."""
    n = np.linalg.norm(a, axis=1, keepdims=True) + 1e-12
    return a / n

# --------------------------
# I/O helpers
# --------------------------
def load_controls(path: str) -> Tuple[pd.DataFrame, str]:
    """Read a gene-by-query TSV and index it by its unique gene identifiers.

    For human MoTrPAC, query columns are tissue/time contrasts. LINCS profiles
    and external control signatures are also supported through the same loader."""
    df = pd.read_csv(path, sep="\t")
    # auto-pick id col
    cand = [c for c in df.columns if c.lower() in ("ensembl_id","gene_id","id","v1","unnamed: 0")]
    id_col = cand[0] if cand else df.columns[0]
    df[id_col] = df[id_col].astype(str)
    if df[id_col].duplicated().any():
        raise ValueError('Duplicate gene identifiers in prepared query matrix: ' + path)
    df = df.set_index(id_col)
    # coerce numerics
    for c in df.columns:
        if not pd.api.types.is_float_dtype(df[c].dtype):
            df[c] = pd.to_numeric(df[c], errors="coerce")
    print(f"[controls] genes={df.shape[0]} samples={df.shape[1]}  id_col={id_col}")
    return df, id_col

def load_norm_stats(model_dir: str):
    """Load the saved training gene order and per-gene means and standard deviations."""
    ns = np.load(os.path.join(model_dir, "norm_stats.npz"), allow_pickle=True)
    mu = ns["mu"].astype(np.float32)
    sigma = ns["sigma"].astype(np.float32)
    genes = ns["genes"].astype(str)
    return mu, sigma, genes

def load_encoder(model_dir: str, device):
    """Restore the fitted encoder on the requested device and return its input/latent dimensions."""
    ckpt = torch.load(os.path.join(model_dir, "encoder.pt"), map_location=device, weights_only=True)
    in_dim = int(ckpt["in_dim"]); emb_dim = int(ckpt["emb_dim"]); hidden = list(ckpt["hidden"])
    enc = MLPEncoder(in_dim=in_dim, emb_dim=emb_dim, hidden=hidden).to(device)
    enc.load_state_dict(ckpt["encoder_state"]); enc.eval()
    print(f"[encoder] in_dim={in_dim} emb_dim={emb_dim} hidden={hidden}")
    return enc, in_dim, emb_dim

# --- centroids loader aware of cell subset ---
def _parse_cell_list(cell_lines_arg: str) -> List[str]:
    """Parse optional cell identifiers while preserving their order and removing duplicates."""
    if not cell_lines_arg:
        return []
    parts = [c.strip() for c in cell_lines_arg.replace(";",",").replace("|",",").split(",") if c.strip()]
    seen, out = set(), []
    for p in parts:
        if p not in seen:
            seen.add(p); out.append(p)
    return out

def load_centroids(model_dir: str, cell_subset: Optional[List[str]] = None):
    """Read global drug centroids or average per-cell centroids over the requested cell subset."""
    cell_subset = cell_subset or []
    per_cell_path = os.path.join(model_dir, "drug_in_cellline_centroids.tsv")
    global_path   = os.path.join(model_dir, "drug_centroids.tsv")

    if cell_subset and os.path.exists(per_cell_path):
        df = pd.read_csv(per_cell_path, sep="\t")
        drug_col = "cmap_name" if "cmap_name" in df.columns else df.columns[0]
        cell_col = "cell_mfc_name" if "cell_mfc_name" in df.columns else None
        zcols = [c for c in df.columns if c.startswith("z_")]
        if cell_col is not None:
            before = df.shape[0]
            df = df[df[cell_col].isin(cell_subset)].copy()
            if df.empty:
                raise RuntimeError(f"No per-cell centroids found for requested cells: {cell_subset}")
            df_agg = df.groupby(drug_col)[zcols].mean().reset_index()
            df_agg = df_agg.rename(columns={drug_col: "Drug"})
            print(f"[centroids] per-cell averaged over {len(cell_subset)} cells; kept {df.shape[0]}/{before} rows; "
                  f"drugs={df_agg.shape[0]} emb_dim={len(zcols)}")
            return df_agg, zcols

    df = pd.read_csv(global_path, sep="\t")
    drug_col = "cmap_name" if "cmap_name" in df.columns else df.columns[0]
    zcols = [c for c in df.columns if c.startswith("z_")]
    print(f"[centroids] GLOBAL centroids; drugs={df.shape[0]} emb_dim={len(zcols)}")
    return df[[drug_col] + zcols].rename(columns={drug_col: "Drug"}), zcols

def load_training_embeddings(model_dir: str, cell_subset: Optional[List[str]] = None):
    """Read saved LINCS profile embeddings, optionally restricted to selected cell models."""
    path = os.path.join(model_dir, "sample_embeddings.tsv")
    if not os.path.exists(path):
        return None, None
    df = pd.read_csv(path, sep="\t")
    if "cmap_name" not in df.columns:
        return None, None
    zcols = [c for c in df.columns if c.startswith("z_")]
    cols = ["Column_name", "cmap_name"] + (["cell_mfc_name"] if "cell_mfc_name" in df.columns else [])
    df = df[cols + zcols].copy().rename(columns={"cmap_name":"Drug"})
    if cell_subset:
        if "cell_mfc_name" in df.columns:
            before = df.shape[0]
            df = df[df["cell_mfc_name"].isin(cell_subset)].copy()
            if df.empty:
                raise RuntimeError(f"No training embeddings for requested cells: {cell_subset}")
            print(f"[trainZ] filtered by cells {cell_subset}: kept {df.shape[0]}/{before} samples")
        else:
            print("[trainZ] WARNING: no 'cell_mfc_name' in training embeddings; cannot filter by cell.")
    return df, zcols

# --------------------------
# Preprocess / standardize
# --------------------------
def standardize_controls(df_ctrl: pd.DataFrame, mu, sigma, train_genes, winsor=None, topk_genes=0):
    """Align queries to training genes and apply the saved per-gene normalization.

    Missing genes use the training mean. Optional clipping and feature selection
    follow normalization. Return a float32 array with queries in rows."""
    m = df_ctrl.reindex(train_genes).to_numpy(dtype=np.float32)  # [G, S]
    m = np.where(np.isnan(m), mu[:,None], m)
    Z = (m - mu[:,None]) / (sigma[:,None] + 1e-12)               # [G, S]
    if winsor is not None and winsor > 0:
        Z = np.clip(Z, -winsor, winsor)
    if topk_genes and topk_genes > 0:
        for j in range(Z.shape[1]):
            col = Z[:, j]
            k = min(topk_genes, len(col))
            idx = np.argpartition(np.abs(col), -k)[-k:]
            mask = np.zeros_like(col, dtype=bool); mask[idx] = True
            col[~mask] = 0.0
            Z[:, j] = col
    X = Z.T  # [S, G]
    return X

def embed(enc: nn.Module, X: np.ndarray, device) -> np.ndarray:
    """Project standardized query rows with the fitted encoder and normalize the latent vectors."""
    out = []
    with torch.no_grad():
        BS = 4096
        for i in range(0, X.shape[0], BS):
            xb = torch.from_numpy(X[i:i+BS]).to(device)
            zb = enc(xb)
            zb = F.normalize(zb, dim=1)
            out.append(zb.cpu().numpy())
    return np.concatenate(out, axis=0)

# --------------------------
# Scoring modes
# --------------------------
def score_centroid(Zq: np.ndarray, centroids: pd.DataFrame, zcols: List[str]) -> np.ndarray:
    """Return the query-by-drug matrix of cosine similarities to drug centroids."""
    C = l2_normalize(centroids[zcols].to_numpy(dtype=np.float32))
    Zq = l2_normalize(Zq)
    return Zq @ C.T  # [S, n_drugs]

def score_nearest(Zq: np.ndarray, trainZ: pd.DataFrame, zcols: List[str], agg: str = "max") -> np.ndarray:
    """Score each drug by its maximum or mean top-five LINCS profile similarity per query."""
    Ztr = l2_normalize(trainZ[zcols].to_numpy(dtype=np.float32))
    Zq  = l2_normalize(Zq)
    S = Zq @ Ztr.T                                  # [S, N_train]
    drugs = trainZ["Drug"].values
    uniq = np.array(sorted(np.unique(drugs)))
    out = np.zeros((S.shape[0], len(uniq)), dtype=np.float32)
    for di, d in enumerate(uniq):
        idx = np.where(drugs == d)[0]
        block = S[:, idx]
        if agg == "max" or block.shape[1] <= 1:
            out[:, di] = block.max(axis=1)
        else:
            k = min(block.shape[1], 5)
            part = np.partition(block, -k, axis=1)[:, -k:]
            out[:, di] = part.mean(axis=1)
    return out  # [S, n_drugs]

# --------------------------
# Bagging utilities
# --------------------------
def _bag_mask_rows(X: np.ndarray, rng: np.random.Generator,
                   keep_frac: float, topk_first: int = 0) -> np.ndarray:
    """
    Return a masked copy of X (rows=samples). Genes not kept are set to 0.
    If topk_first>0, first restrict to top-|x| genes per row before random keep.
    """
    S, G = X.shape
    Y = np.zeros_like(X)
    for i in range(S):
        row = X[i]
        if topk_first and topk_first > 0:
            k = min(topk_first, G)
            idx_top = np.argpartition(np.abs(row), -k)[-k:]
            cand = idx_top
        else:
            cand = np.arange(G)
        k_keep = max(1, int(np.ceil(keep_frac * len(cand))))
        keep = rng.choice(cand, size=k_keep, replace=False)
        Y[i, keep] = row[keep]
    return Y

def bagged_scores(enc, X, device,
                  score_mode: str,
                  centroids: Optional[pd.DataFrame],
                  trainZ: Optional[pd.DataFrame],
                  zcols: List[str],
                  bag_reps: int = 1,
                  keep_lo: float = 0.5,
                  keep_hi: float = 0.7,
                  topk_first: int = 0,
                  agg_nn: str = "topk_mean",
                  agg_bag: str = "mean",
                  seed: int = 13) -> Tuple[np.ndarray, List[str]]:
    """
    Compute scores with M replicate masks and aggregate across replicates.
    Returns (scores[S, n_drugs], drug_names[list]).
    """
    assert 0 < keep_lo <= keep_hi <= 1.0
    rng = np.random.default_rng(seed)
    S = X.shape[0]

    # Get drug order & scoring closure
    if score_mode == "centroid":
        drugs = list(centroids["Drug"].values)
        def score_once(Zq): return score_centroid(Zq, centroids, zcols)
    elif score_mode == "nearest":
        drugs = sorted(trainZ["Drug"].unique().tolist())
        def score_once(Zq): return score_nearest(Zq, trainZ, zcols, agg=agg_nn)
    else:
        raise ValueError("bagged_scores expects centroid or nearest (not logreg).")

    running = np.zeros((S, len(drugs)), dtype=np.float32)
    reps = max(1, int(bag_reps))
    for m in range(reps):
        keep_frac = rng.uniform(keep_lo, keep_hi)
        Xm = _bag_mask_rows(X, rng, keep_frac=keep_frac, topk_first=topk_first)
        Zq = embed(enc, Xm, device)
        Sm = score_once(Zq)  # [S, n_drugs]
        if agg_bag == "median":
            # Incremental median would be heavy; just accumulate and take median at end.
            if m == 0:
                stack = np.empty((reps, S, len(drugs)), dtype=np.float32)
            stack[m] = Sm
        else:
            running += Sm

    if agg_bag == "median":
        scores = np.median(stack[:reps], axis=0)
    else:
        scores = running / float(reps)

    return scores, drugs

# --------------------------
# Synonyms (optional)
# --------------------------
DEFAULT_SYNONYMS = {
    "isoprenaline": ["isoprenaline","isoproterenol"],
    "ibmx": ["IBMX","3-isobutyl-1-methylxanthine","isobutylmethylxanthine"],
    "atorvastatin": ["atorvastatin","atorvastin"],
    "rosiglitazone": ["rosiglitazone","BRL-49653"],
    "metformin": ["metformin"],
    "dexamethasone": ["dexamethasone","hydrocortisone","prednisolone","prednisone"],
    "tnf": ["tnf","tnf-alpha","tumor necrosis factor"],
    "igf1": ["igf1","insulin-like growth factor 1","IGF-1"]
}

# --------------------------
# Main
# --------------------------
def main():
    """Parse prediction settings and export long, ranked and wide query-to-drug score tables."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--controls", required=True)
    ap.add_argument("--direction", choices=["mimetic", "antagonistic"], default="mimetic")
    ap.add_argument("--model_dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--overwrite", action="store_true", help="Replace existing score tables in outdir")

    ap.add_argument("--score_mode", choices=["centroid","nearest","logreg"], default="nearest")
    ap.add_argument("--nearest_agg", choices=["max","topk_mean"], default="max")

    ap.add_argument("--winsor", type=float, default=5.0, help="clip standardized gene z to ±winsor; 0 disables")
    ap.add_argument("--topk_genes", type=int, default=0, help="keep top-|z| genes per sample; 0 disables")

    # Bagging (dropout on genes at inference)
    ap.add_argument("--bag_reps", type=int, default=1, help="M replicates; 1 disables bagging")
    ap.add_argument("--bag_keep_lo", type=float, default=0.5, help="lower bound of kept-gene fraction")
    ap.add_argument("--bag_keep_hi", type=float, default=0.7, help="upper bound of kept-gene fraction")
    ap.add_argument("--bag_topk_first", type=int, default=0, help="if >0, restrict to top-|z| K genes before random keep")
    ap.add_argument("--bag_agg", choices=["mean","median"], default="mean")
    ap.add_argument("--bag_seed", type=int, default=13)

    ap.add_argument("--topk", type=int, default=10)

    # Restrict scoring to subset of cell lines
    ap.add_argument("--cell_lines", type=str, default="",
                    help="Comma/semicolon/pipe-separated cell_mfc_name(s). If given: "
                         "centroid mode uses per-cell centroids averaged over these cells (if available); "
                         "nearest mode filters training embeddings to these cells.")
    args = ap.parse_args()

    if not args.overwrite and os.path.isdir(args.outdir):
        if any(name.startswith('control_') and name.endswith('.tsv') for name in os.listdir(args.outdir)):
            raise FileExistsError('Prediction tables already exist; choose a new output directory or use --overwrite: ' + args.outdir)
    os.makedirs(args.outdir, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print("Device:", device)

    # Parse cell subset
    cell_subset = _parse_cell_list(args.cell_lines)
    if cell_subset:
        print(f"[cells] restricting to {cell_subset}")
    else:
        print("[cells] using ALL cells (global)")

    # Load controls
    print("Loading controls…")
    df_ctrl, id_col = load_controls(args.controls)
    if args.direction == 'antagonistic':
        df_ctrl = -df_ctrl

    # Load model bits
    print("Loading norm stats…")
    mu, sigma, train_genes = load_norm_stats(args.model_dir)
    print("[model genes]", len(train_genes))
    print("Loading encoder…")
    enc, in_dim, emb_dim = load_encoder(args.model_dir, device)
    print("Loading centroids/embeddings…")
    centroids, zcols_c = load_centroids(args.model_dir, cell_subset=cell_subset)
    trainZ, zcols_tr = (load_training_embeddings(args.model_dir, cell_subset=cell_subset)
                       if args.score_mode in ("nearest", "logreg") else (None, None))
    if args.score_mode in ("nearest","logreg"):
        if trainZ is None:
            raise RuntimeError("Training embeddings sample_embeddings.tsv not found in model_dir. "
                               "Re-run training to produce it, or use --score_mode centroid.")
        zcols = zcols_tr
    else:
        zcols = zcols_c

    # Align + standardize (to full dense X; masking happens in bagging)
    print("Aligning & standardizing controls…")
    X = standardize_controls(df_ctrl, mu, sigma, train_genes,
                             winsor=(args.winsor if args.winsor and args.winsor>0 else None),
                             topk_genes=args.topk_genes)
    print(f"[controls aligned] samples={X.shape[0]} genes={X.shape[1]}")

    # -------- Score (with optional bagging) --------
    print(f"Scoring mode: {args.score_mode}")
    if args.score_mode == "logreg":
        # keep the old path unchanged if you need it
        from sklearn.linear_model import LogisticRegression
        from sklearn.preprocessing import LabelEncoder
        Zq = embed(enc, X, device)
        Ztr = trainZ[zcols].to_numpy(dtype=np.float32)
        y = trainZ["Drug"].astype(str).values
        le = LabelEncoder(); y_enc = le.fit_transform(y)
        clf = LogisticRegression(max_iter=2000, n_jobs=-1, class_weight="balanced", solver="saga")
        clf.fit(Ztr, y_enc)
        P = clf.predict_proba(Zq)
        drug_names = list(le.classes_)
        scores = P  # [S, n_drugs]
    else:
        scores, drug_names = bagged_scores(
            enc=enc, X=X, device=device,
            score_mode=args.score_mode,
            centroids=centroids if args.score_mode=="centroid" else None,
            trainZ=trainZ if args.score_mode=="nearest" else None,
            zcols=zcols,
            bag_reps=args.bag_reps,
            keep_lo=args.bag_keep_lo,
            keep_hi=args.bag_keep_hi,
            topk_first=args.bag_topk_first,
            agg_nn=args.nearest_agg,
            agg_bag=args.bag_agg,
            seed=args.bag_seed
        )

    # Write wide scores
    wide = pd.DataFrame(scores, index=df_ctrl.columns, columns=drug_names)
    wide.index.name = "Column_name"
    scope_tag = ("global" if not cell_subset else "cells_" + "_".join([c.replace(' ','_') for c in cell_subset]))
    out_wide = os.path.join(args.outdir, f"control_scores_wide__{scope_tag}.tsv")
    wide.to_csv(out_wide, sep="\t")
    print("Wrote: " + out_wide)

    # Long/tidy
    long = wide.reset_index().melt(id_vars="Column_name", var_name="Drug", value_name="Score")
    out_long = os.path.join(args.outdir, f"control_scores_long__{scope_tag}.tsv")
    long.to_csv(out_long, sep="\t", index=False)
    print("Wrote: " + out_long)

    # Topk predictions table
    rows = []
    for sid, row in wide.iterrows():
        vals = row.values
        order = np.argsort(-vals)
        top_idx = order[:args.topk]
        top_scores = vals[top_idx]
        top_labels = row.index[top_idx].tolist()
        rows.append({
            "Column_name": sid,
            "top1_drug": top_labels[0],
            "top1_score": float(top_scores[0]),
            "top1_margin": float(top_scores[0] - top_scores[1]) if len(top_scores) > 1 else np.nan,
            "topk_labels": "|".join(top_labels),
            "topk_scores": "|".join([f"{s:.4f}" for s in top_scores]),
            "cell_scope": scope_tag,
            "score_mode": args.score_mode
        })
    pred = pd.DataFrame(rows)
    out_pred = os.path.join(args.outdir, f"control_predictions__{scope_tag}.tsv")
    pred.to_csv(out_pred, sep="\t", index=False)
    print("Wrote: " + out_pred)

if __name__ == "__main__":
    main()
