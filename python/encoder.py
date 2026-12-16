"""Train the transferred LINCS contrastive encoder.

All inputs and the model output directory are explicit CLI arguments. The R
pipeline constructs them from R/project.R; importing this module defines
functions only. Architecture, loss, augmentation and training settings follow
the transferred stable Windows implementation.
"""

import argparse
import csv
import json
import os
import random
from typing import Tuple, Dict, List, Optional, Set

import numpy as np
import pandas as pd
from tqdm import tqdm

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader

# ---------------------------
# Utils: I/O, seeding, normalization
# ---------------------------

CAND_SAMPLE = ["Column_name", "column_name", "column", "col", "Sample", "sample", "sample_id"]
CAND_DRUG   = ["cmap_name", "drug", "compound", "Drug", "Compound"]
CAND_CELL   = ["cell_mfc_name", "Cell_line", "cell_line", "cell", "Cell"]


def set_seeds(seed: int):
    """Seed Python, NumPy and PyTorch and request deterministic training operations."""
    os.environ["PYTHONHASHSEED"] = str(seed)
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    try:
        torch.use_deterministic_algorithms(True)
    except Exception:
        pass
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False


def _norm_cols(cols: List[str]) -> List[str]:
    """Strip whitespace and surrounding quotes from table column names."""
    out = []
    for c in cols:
        if isinstance(c, str):
            out.append(c.strip().strip('"').strip("'"))
        else:
            out.append(str(c))
    return out


def _parse_cell_list(txt: Optional[str]) -> Optional[Set[str]]:
    """Parse optional comma-, semicolon- or pipe-separated LINCS cell identifiers."""
    if not txt:
        return None
    parts = []
    for token in txt.replace(";", ",").replace("|", ",").split(","):
        token = token.strip()
        if token:
            parts.append(token)
    return set(parts) if parts else None


def find_col(df: pd.DataFrame, candidates: List[str]) -> str:
    """Find a metadata column by case-insensitive candidate names, then substring matching."""
    lower_map = {c.lower(): c for c in df.columns}
    for cand in candidates:
        for k in list(lower_map.keys()):
            if k == cand.lower():
                return lower_map[k]
    # fuzzy contains
    for cand in candidates:
        for k in list(lower_map.keys()):
            if cand.lower() in k:
                return lower_map[k]
    raise KeyError(f"Could not find any of {candidates} in columns: {list(df.columns)[:10]} ...")


def load_metadata(meta_path: str) -> pd.DataFrame:
    # Handle quoted headers and possible stray index col
    """Read LINCS profile metadata as strings and normalize its column names and labels."""
    df = pd.read_csv(meta_path, sep='\t', engine='python', dtype=str, quoting=csv.QUOTE_NONE)
    df.columns = _norm_cols(list(df.columns))

    # If first column looks like an unnamed index with numbers, drop it
    known = {c.lower() for c in CAND_SAMPLE + CAND_DRUG + CAND_CELL}
    if df.shape[1] >= 4 and (df.columns[0].lower() not in known):
        cand_last = _norm_cols(list(df.columns[-3:]))
        if set([c.lower() for c in cand_last]).issuperset({"column_name", "cmap_name", "cell_mfc_name"}):
            df = df.iloc[:, -3:]
            df.columns = ["cell_mfc_name", "Column_name", "cmap_name"]  # enforce order

    # Normalize whitespace/quotes in values
    for col in df.columns:
        df[col] = df[col].astype(str).str.strip().str.strip('"').str.strip("'")
    return df


def load_expression(expr_path: str) -> pd.DataFrame:
    """
    Fast, robust loader for expression (genes x samples).
    - Feather (.feather/.ft): auto-detect the gene-ID column (prefers ENSG-like), then set it as index; numeric columns → float32
    - TSV: auto-detect ID column similarly; numeric columns → float32
    """
    import re

    def _pick_id_col(cols, df_sample=None):
        cols = [str(c).strip().strip('"').strip("'") for c in cols]
        lower = {c.lower(): c for c in cols}
        # 1) Prefer common gene-id names (case-insensitive)
        for p in ['ensembl_id', 'ensembl', 'gene', 'gene_id', 'v1', 'unnamed: 0', 'id']:
            if p in lower:
                return lower[p]
        # 2) Otherwise, pick the column with most ENSG-looking values
        if df_sample is not None:
            ens = re.compile(r'^ENSG\d+(?:\.\d+)?$', re.I)
            counts = {c: int(df_sample[c].astype(str).str.match(ens).sum()) for c in cols}
            return max(counts, key=counts.get)
        return cols[0]

    # ---- Feather fast path ----
    if expr_path.lower().endswith(('.feather', '.ft')):
        X = pd.read_feather(expr_path)
        X.columns = [str(c).strip().strip('"').strip("'") for c in X.columns]
        id_col = _pick_id_col(X.columns, df_sample=X.head(5000))
        # sanity: if chosen column doesn't look like ENSG, try to find one that does
        if not X[id_col].astype(str).head(10).str.startswith(('ENSG', 'ensg', 'ENST', 'Gene', 'gene')).any():
            ens_cols = [c for c in X.columns if X[c].astype(str).head(50).str.match(r'^ENSG\d+(?:\.\d+)?$', case=False).any()]
            if ens_cols:
                id_col = ens_cols[0]
        X[id_col] = X[id_col].astype('string')
        X = X.set_index(id_col)
        # ensure numeric float32 for data columns
        for c in X.columns:
            if not pd.api.types.is_float_dtype(X[c].dtype):
                X[c] = pd.to_numeric(X[c], errors='coerce')
        X = X.astype(np.float32, copy=False)
        print(f"[load_expression] (feather) Using ID column: {id_col} | genes={X.shape[0]} samples={X.shape[1]}")
        return X

    # ---- TSV path (auto-detect ID col, then type-coerce) ----
    hdr = pd.read_csv(expr_path, sep="\t", nrows=1, engine="c")
    hdr.columns = [str(c).strip().strip('"').strip("'") for c in hdr.columns]
    id_col = hdr.columns[0]
    sample_df = pd.read_csv(expr_path, sep="\t", nrows=5000, engine="c")
    sample_df.columns = [str(c).strip().strip('"').strip("'") for c in sample_df.columns]
    id_col = _pick_id_col(sample_df.columns, df_sample=sample_df)

    dtype_map = {id_col: "string"}
    for c in sample_df.columns:
        if c != id_col:
            dtype_map[c] = "float32"

    X = pd.read_csv(expr_path, sep="\t", engine="c", dtype=dtype_map, na_values=["NA","NaN","nan",""])
    X.columns = [str(c).strip().strip('"').strip("'") for c in X.columns]
    X = X.set_index(id_col)
    for c in X.columns:
        if not pd.api.types.is_float_dtype(X[c].dtype):
            X[c] = pd.to_numeric(X[c], errors='coerce')
    X = X.astype(np.float32, copy=False)
    print(f"[load_expression] (tsv) Using ID column: {id_col} | genes={X.shape[0]} samples={X.shape[1]}")
    return X


def align_and_standardize(
    X_gxs: pd.DataFrame,
    meta: pd.DataFrame,
    label_scope: str,
    min_per_label: int = 2,
    train_cell_filter: Optional[Set[str]] = None
) -> Tuple[np.ndarray, np.ndarray, List[str], Dict[str, int], Dict[str, int], Dict[str, int], np.ndarray, np.ndarray, pd.DataFrame]:
    """
    Returns:
      Xz_sxg : standardized features (samples x genes)
      y      : label indices (by chosen scope)
      sample_ids_order : list of sample ids used
      label_to_idx     : mapping for the y labels
      drug_to_idx      : cmap_name → id
      cell_to_idx      : cell_mfc_name → id
      mu, sigma        : per-gene mean/std used
      meta_used        : filtered, ordered metadata used for X alignment
    """
    # Find columns
    col_sample = find_col(meta, CAND_SAMPLE)
    col_drug   = find_col(meta, CAND_DRUG)
    col_cell   = None
    try:
        col_cell = find_col(meta, CAND_CELL)
    except Exception:
        pass

    # Keep only samples that exist in expression
    sample_cols = [str(c) for c in list(X_gxs.columns)]
    meta = meta[meta[col_sample].isin(sample_cols)].copy()
    if meta.empty:
        raise RuntimeError("No overlapping samples between metadata and expression columns.")

    # Optional: filter training cells
    if (train_cell_filter is not None) and (col_cell is not None) and (col_cell in meta.columns):
        meta = meta[meta[col_cell].isin(train_cell_filter)].copy()
        if meta.empty:
            raise RuntimeError("After --train_cells filtering, no samples remain.")

    # Build labels per sample
    meta['_drug'] = meta[col_drug].astype(str)
    if col_cell is not None:
        meta['_cell'] = meta[col_cell].astype(str)
    else:
        meta['_cell'] = 'NA'

    if label_scope == 'drug':
        meta['_label'] = meta['_drug']
    elif label_scope == 'drug_in_cellline':
        meta['_label'] = meta['_drug'] + '||' + meta['_cell']
    else:
        raise ValueError("label_scope must be 'drug' or 'drug_in_cellline'")

    # Filter labels with at least min_per_label samples
    vc = meta['_label'].value_counts()
    keep_labels = set(vc[vc >= min_per_label].index)
    meta = meta[meta['_label'].isin(keep_labels)].copy()
    if meta.empty:
        raise RuntimeError(f"After filtering labels with >= {min_per_label} samples, nothing remains.")

    # Canonical/stable order before alignment
    meta = meta.sort_values([col_drug, '_cell', col_sample], kind='mergesort').copy()

    # Order expression columns to meta order
    sample_ids_order = meta[col_sample].tolist()
    X_use = X_gxs.loc[:, sample_ids_order]

    # Standardize per gene across samples (z-score)
    mu = X_use.mean(axis=1).to_numpy(dtype=np.float32)
    sigma = X_use.std(axis=1).to_numpy(dtype=np.float32)
    sigma[sigma == 0] = 1.0
    Xz = ((X_use.to_numpy(dtype=np.float32) - mu[:, None]) / sigma[:, None]).astype(np.float32)
    Xz_sxg = Xz.T  # samples x genes

    # Build label indices
    labels = meta['_label'].tolist()
    uniq_labels = sorted(list(set(labels)))
    label_to_idx = {lab: i for i, lab in enumerate(uniq_labels)}
    y = np.array([label_to_idx[lab] for lab in labels], dtype=np.int64)

    # Also record drug and cell encodings
    drugs = meta['_drug'].tolist()
    cells = meta['_cell'].tolist()
    uniq_drug = sorted(list(set(drugs)))
    uniq_cell = sorted(list(set(cells)))
    drug_to_idx = {d: i for i, d in enumerate(uniq_drug)}
    cell_to_idx = {c: i for i, c in enumerate(uniq_cell)}

    return Xz_sxg, y, sample_ids_order, label_to_idx, drug_to_idx, cell_to_idx, mu, sigma, meta


def write_df_safe(df: pd.DataFrame, path: str, sep: str = '\t'):
    """Write to the declared pipeline path; propagate I/O failures."""
    df.to_csv(path, sep=sep, index=False)


# ---------------------------
# Dataset with simple augmentations
# ---------------------------

class ContrastiveDataset(Dataset):
    """Yield two augmented views, a class label and the identifier of each LINCS profile."""
    def __init__(self, X: np.ndarray, y: np.ndarray, ids: List[str], p_drop: float = 0.1, noise_std: float = 0.05):
        self.X = X  # [N, G]
        self.y = y
        self.ids = ids
        self.p_drop = p_drop
        self.noise_std = noise_std

    def __len__(self):
        return self.X.shape[0]

    def _augment(self, x: torch.Tensor) -> torch.Tensor:
        # Feature dropout
        if self.p_drop > 0:
            mask = torch.rand_like(x).bernoulli_(1 - self.p_drop)
            x = x * mask
        # Gaussian noise
        if self.noise_std > 0:
            x = x + torch.randn_like(x) * self.noise_std
        return x

    def __getitem__(self, idx):
        v = torch.from_numpy(self.X[idx])  # float32
        y = int(self.y[idx])
        # two views
        v1 = self._augment(v.clone())
        v2 = self._augment(v.clone())
        return v1, v2, y, self.ids[idx]


# ---------------------------
# Encoder + projection head
# ---------------------------

class MLPEncoder(nn.Module):
    """Map gene features to the latent response space using the saved MLP architecture."""
    def __init__(self, in_dim: int, emb_dim: int = 128, hidden: List[int] = [1024, 512], dropout: float = 0.1):
        super().__init__()
        dims = [in_dim] + hidden
        layers = []
        for i in range(len(dims) - 1):
            layers += [nn.Linear(dims[i], dims[i+1]), nn.ReLU(inplace=True), nn.Dropout(dropout)]
        self.backbone = nn.Sequential(*layers)
        self.ln = nn.LayerNorm(hidden[-1])
        self.head = nn.Linear(hidden[-1], emb_dim)

    def forward(self, x):  # x: [B, G]
        h = self.backbone(x)
        h = self.ln(h)
        z = self.head(h)
        return z  # [B, emb_dim]


class ProjectionHead(nn.Module):
    """Project latent responses into the space used by the contrastive training loss."""
    def __init__(self, in_dim: int, proj_dim: int = 128):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, in_dim), nn.ReLU(inplace=True), nn.Linear(in_dim, proj_dim)
        )

    def forward(self, z):
        return self.net(z)


# ---------------------------
# Supervised Contrastive Loss (Khosla et al.)
# ---------------------------

def supervised_contrastive_loss(z1, z2, labels, temperature: float = 0.2):
    """
    z1, z2: [B, D] projected and L2-normalized
    labels: [B] int64
    Returns scalar loss.
    """
    device = z1.device
    B = z1.size(0)
    z = torch.cat([z1, z2], dim=0)  # [2B, D]
    z = F.normalize(z, dim=1)

    # Similarity matrix
    sim = torch.matmul(z, z.t()) / temperature  # [2B, 2B]

    # Mask: remove self
    mask = torch.eye(2*B, dtype=torch.bool, device=device)

    # Labels for 2B: duplicate
    y = torch.cat([labels, labels], dim=0)

    # Positive mask (same label), exclude self
    pos_mask = (y.unsqueeze(0) == y.unsqueeze(1)) & (~mask)

    # For each anchor i, compute log prob over positives
    exp_sim = torch.exp(sim) * (~mask)  # zero diagonal
    log_prob = sim - torch.log(exp_sim.sum(dim=1, keepdim=True) + 1e-12)

    # For each anchor, average log-likelihood over positives
    pos_counts = pos_mask.sum(dim=1)
    # Avoid divide-by-zero: if no positives, contribute 0
    mean_log_prob_pos = (log_prob * pos_mask).sum(dim=1) / torch.clamp(pos_counts, min=1)

    # Only anchors with at least 1 positive should count; build weights
    valid = (pos_counts > 0).float()
    loss = - (valid * mean_log_prob_pos).sum() / torch.clamp(valid.sum(), min=1.0)
    return loss


# ---------------------------
# Training / Embedding / Eval
# ---------------------------

def train_model(X, y, ids, emb_dim, hidden, batch_size, epochs, lr, outdir, device, temperature=0.2,
                p_drop=0.1, noise_std=0.05, seed: int = 1337, warmup_frac: float = 0.1, ema_decay: float = 0.999):
    """Fit the contrastive encoder and save checkpoints using the supplied settings.

    X contains standardized LINCS profiles in rows; y contains drug or drug-cell
    labels. Return the final EMA encoder and projection head. Existing checkpoint
    protection is enforced by the command-line entry point before this function."""
    N, G = X.shape
    os.makedirs(outdir, exist_ok=True)

    ds = ContrastiveDataset(X, y, ids, p_drop=p_drop, noise_std=noise_std)
    # Deterministic generator for shuffling
    g = torch.Generator()
    g.manual_seed(seed)
    dl = DataLoader(ds, batch_size=batch_size, shuffle=True, drop_last=True, num_workers=0, generator=g)

    enc = MLPEncoder(in_dim=G, emb_dim=emb_dim, hidden=hidden).to(device)
    proj = ProjectionHead(in_dim=emb_dim, proj_dim=emb_dim).to(device)

    opt = torch.optim.AdamW(list(enc.parameters()) + list(proj.parameters()), lr=lr, weight_decay=1e-4)

    # Cosine LR schedule with warmup
    steps_per_epoch = max(1, len(dl))
    total_steps = max(1, epochs * steps_per_epoch)
    warmup_steps = int(warmup_frac * total_steps)

    def lr_lambda(step):
        if step < warmup_steps:
            return max(1e-8, step / max(1, warmup_steps))
        progress = (step - warmup_steps) / max(1, (total_steps - warmup_steps))
        return 0.5 * (1 + np.cos(np.pi * progress))

    scheduler = torch.optim.lr_scheduler.LambdaLR(opt, lr_lambda=lr_lambda)

    # EMA encoder for stability
    ema_enc = MLPEncoder(in_dim=G, emb_dim=emb_dim, hidden=hidden).to(device)
    ema_enc.load_state_dict(enc.state_dict())

    @torch.no_grad()
    def _ema_update():
        for p, q in zip(enc.parameters(), ema_enc.parameters()):
            q.data.mul_(ema_decay).add_(p.data, alpha=1 - ema_decay)

    best_loss = float('inf')
    global_step = 0

    for epoch in range(1, epochs+1):
        enc.train(); proj.train()
        epoch_loss = 0.0
        for v1, v2, labels, _ in dl:
            v1 = v1.to(device, non_blocking=True)
            v2 = v2.to(device, non_blocking=True)
            labels = torch.as_tensor(labels, dtype=torch.long, device=device)

            z1 = enc(v1)
            z2 = enc(v2)
            p1 = proj(z1)
            p2 = proj(z2)

            loss = supervised_contrastive_loss(p1, p2, labels, temperature=temperature)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            nn.utils.clip_grad_norm_(list(enc.parameters()) + list(proj.parameters()), 5.0)
            opt.step()
            _ema_update()

            scheduler.step()
            global_step += 1

            epoch_loss += float(loss.item())
        epoch_loss /= max(1, len(dl))
        curr_lr = scheduler.get_last_lr()[0]
        print(f"Epoch {epoch}/{epochs} - loss {epoch_loss:.4f} - lr {curr_lr:.2e}")

        # Simple checkpointing (save EMA encoder)
        if epoch_loss < best_loss:
            best_loss = epoch_loss
            torch.save({
                'encoder_state': ema_enc.state_dict(),
                'proj_state': proj.state_dict(),
                'in_dim': G,
                'emb_dim': emb_dim,
                'hidden': hidden,
            }, os.path.join(outdir, 'encoder.pt'))

    # Save final (EMA)
    torch.save({
        'encoder_state': ema_enc.state_dict(),
        'proj_state': proj.state_dict(),
        'in_dim': G,
        'emb_dim': emb_dim,
        'hidden': hidden,
    }, os.path.join(outdir, 'encoder_last.pt'))

    return ema_enc.eval(), proj.eval()


def embed_all(enc: MLPEncoder, X: np.ndarray, ids: List[str], device) -> pd.DataFrame:
    """Return unit-length embeddings for all supplied LINCS profiles, indexed by profile ID."""
    enc.eval()
    with torch.no_grad():
        Z_list = []
        BS = 4096
        for i in range(0, X.shape[0], BS):
            xb = torch.from_numpy(X[i:i+BS]).to(device)
            zb = enc(xb)
            zb = F.normalize(zb, dim=1)  # normalize embeddings
            Z_list.append(zb.cpu().numpy())
        Z = np.concatenate(Z_list, axis=0)
    cols = [f"z_{i+1}" for i in range(Z.shape[1])]
    dfZ = pd.DataFrame(Z, index=ids, columns=cols)
    dfZ.index.name = 'Column_name'
    return dfZ


def _ensure_column_name(dfZ: pd.DataFrame) -> pd.DataFrame:
    """Normalize the profile-identifier column name after merging embedding tables."""
    if 'Column_name' not in dfZ.columns:
        for cand in ['Column_name_x','Column_name_y','index','sample','Sample','column_name','col']:
            if cand in dfZ.columns:
                dfZ = dfZ.rename(columns={cand: 'Column_name'})
                break
    if 'Column_name' not in dfZ.columns:
        raise KeyError("Could not find sample id column (Column_name) in embeddings table.")
    return dfZ


def compute_centroids_global(dfZ_with_labels: pd.DataFrame, zcols: List[str]) -> pd.DataFrame:
    """Average profile embeddings by compound and retain the number of contributing profiles."""
    cent = dfZ_with_labels.groupby('cmap_name')[zcols].mean().reset_index()
    cent['n'] = dfZ_with_labels.groupby('cmap_name').size().values
    return cent


def compute_centroids_by_cell(dfZ_with_labels: pd.DataFrame, zcols: List[str]) -> pd.DataFrame:
    """Average profile embeddings within each compound and LINCS cell-model combination."""
    if 'cell_mfc_name' not in dfZ_with_labels.columns:
        return pd.DataFrame(columns=['cmap_name','cell_mfc_name'] + zcols + ['n'])
    gb = dfZ_with_labels.groupby(['cmap_name','cell_mfc_name'])[zcols].mean().reset_index()
    gb['n'] = dfZ_with_labels.groupby(['cmap_name','cell_mfc_name']).size().values
    return gb


def eval_learnability_latent(dfZ: pd.DataFrame, meta: pd.DataFrame, out_path: str,
                             eval_cell_filter: Optional[Set[str]] = None):
    """Write within-data AUROC/AUPRC evaluations for each eligible cell-drug pair.

    Positive profiles use leave-one-out centroids; negatives use the compound
    centroid. The encoder was fitted on these profiles, so this is a learnability
    summary rather than independent validation."""
    from sklearn.metrics import roc_auc_score, average_precision_score

    col_sample = find_col(meta, CAND_SAMPLE)
    col_drug = find_col(meta, CAND_DRUG)
    try:
        col_cell = find_col(meta, CAND_CELL)
    except Exception:
        col_cell = None

    df = dfZ.reset_index().merge(meta, left_on='Column_name', right_on=col_sample, how='inner')
    if col_cell is None or col_cell not in df.columns:
        df['_cell'] = 'NA'
    else:
        df['_cell'] = df[col_cell]
    df['_drug'] = df[col_drug]

    if eval_cell_filter is not None and '_cell' in df.columns:
        df = df[df['_cell'].isin(eval_cell_filter)].copy()

    Z_cols = [c for c in dfZ.columns]
    rows = []
    for cell, gcell in tqdm(df.groupby('_cell'), desc='Eval cell lines'):
        for drug, g in gcell.groupby('_drug'):
            pos = g[Z_cols].to_numpy(dtype=np.float32)  # [n_pos, D]
            neg = gcell[gcell['_drug'] != drug][Z_cols].to_numpy(dtype=np.float32)  # [n_neg, D]
            n_pos, n_neg = len(pos), len(neg)
            if n_pos < 2 or n_neg < 1:
                continue

            # Vectorized LOO cosine for positives
            sum_pos = pos.sum(axis=0, keepdims=True)               # [1, D]
            ci_all  = (sum_pos - pos) / (n_pos - 1)                # [n_pos, D]
            pos_norm = np.linalg.norm(pos, axis=1)                 # [n_pos]
            ci_norm  = np.linalg.norm(ci_all, axis=1)              # [n_pos]
            pos_scores = (pos * ci_all).sum(axis=1) / (pos_norm * ci_norm + 1e-12)  # [n_pos]

            # Cosine to centroid for negatives
            centroid = pos.mean(axis=0, keepdims=True)             # [1, D]
            neg_norm = np.linalg.norm(neg, axis=1)                 # [n_neg]
            c_norm   = float(np.linalg.norm(centroid))
            if n_neg > 0:
                neg_scores = (neg @ centroid.T).reshape(-1) / (neg_norm * c_norm + 1e-12)
            else:
                neg_scores = np.empty((0,), dtype=np.float32)

            scores = np.concatenate([pos_scores, neg_scores])
            labels = np.concatenate([np.ones(n_pos, dtype=int), np.zeros(n_neg, dtype=int)])

            try:
                auroc = roc_auc_score(labels, scores)
            except Exception:
                auroc = np.nan
            try:
                auprc = average_precision_score(labels, scores)
            except Exception:
                auprc = np.nan

            rows.append({
                'Cell_line': cell,
                'Drug': drug,
                'n_pos': int(n_pos),
                'n_neg': int(n_neg),
                'AUROC': float(auroc),
                'AUPRC': float(auprc),
                'MeanCos_Pos': float(np.mean(pos_scores)) if n_pos else np.nan,
                'MeanCos_Neg': float(np.mean(neg_scores)) if n_neg else np.nan,
            })

    if rows:
        out = pd.DataFrame(rows).sort_values(['Cell_line','AUROC'], ascending=[True, False])
        write_df_safe(out, out_path, sep='\t')
        print(f"Wrote eval: {out_path}  (rows={len(out)})")
    else:
        print("No eval rows produced (insufficient positives/negatives?).")


# ---------------------------
# Main
# ---------------------------

def main():
    """Parse training arguments, prepare LINCS features, fit the model and export saved results."""
    p = argparse.ArgumentParser()
    p.add_argument('--expr', required=True, help='Path to expression matrix (.tsv or .feather)')
    p.add_argument('--meta', required=True, help='Path to Column_name_cmap_name_selection.txt')
    p.add_argument('--outdir', required=True)
    p.add_argument('--label_scope', choices=['drug','drug_in_cellline'], default='drug')
    p.add_argument('--min_per_label', type=int, default=2)
    p.add_argument('--epochs', type=int, default=16)
    p.add_argument('--batch', type=int, default=2048)
    p.add_argument('--emb', type=int, default=128)
    p.add_argument('--hidden', type=int, nargs='+', default=[1024, 512])
    p.add_argument('--lr', type=float, default=1e-3)
    p.add_argument('--temperature', type=float, default=0.15)
    p.add_argument('--p_drop', type=float, default=0.05)
    p.add_argument('--noise_std', type=float, default=0.02)
    p.add_argument('--seed', type=int, default=1337)
    p.add_argument('--warmup_frac', type=float, default=0.10, help='fraction of total steps used for LR warmup')
    p.add_argument('--ema_decay', type=float, default=0.999, help='EMA decay for encoder weights')
    p.add_argument('--train_cells', type=str, default='', help='Comma/semicolon/pipe-separated cell lines to KEEP for training.')
    p.add_argument('--eval_cells',  type=str, default='', help='Comma/semicolon/pipe-separated cell lines to KEEP for eval.')
    args = p.parse_args()

    if os.path.exists(os.path.join(args.outdir, 'encoder.pt')):
        raise FileExistsError('A trained model already exists; choose a new output directory: ' + args.outdir)
    os.makedirs(args.outdir, exist_ok=True)

    # Device: prefer CUDA if available & compatible, else CPU
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print('Device:', device)

    # Seeding for determinism
    set_seeds(args.seed)

    # Load
    print('Loading metadata…')
    meta = load_metadata(args.meta)
    print('Loading expression…')
    X_gxs = load_expression(args.expr)

    # Gene-ID sanity check
    ens_rate = pd.Series(X_gxs.index.astype(str)).str.match(r'^ENSG\d+(?:\.\d+)?$', case=False).mean()
    print(f"[genes] ENSG-like fraction = {ens_rate:.3f}")
    if ens_rate < 0.5:
        print("[WARN] Many non-ENSG IDs detected. Verify the ID column chosen by load_expression().")

    # Parse optional cell filters
    train_filter = _parse_cell_list(args.train_cells)
    eval_filter  = _parse_cell_list(args.eval_cells)

    # Align & standardize (optionally restricting training cells)
    print('Aligning and standardizing…')
    X, y, ids, label_to_idx, drug_to_idx, cell_to_idx, mu, sigma, meta_used = align_and_standardize(
        X_gxs, meta, label_scope=args.label_scope, min_per_label=args.min_per_label,
        train_cell_filter=train_filter)
    N, G = X.shape
    print(f'Samples: {N}  Genes: {G}  Labels: {len(label_to_idx)}')

    # Log counts for reproducibility
    counts_drug = meta_used['_drug'].value_counts().to_dict()
    counts_cell = meta_used['_cell'].value_counts().to_dict()
    counts_combo = meta_used.groupby(['_drug','_cell']).size().sort_values(ascending=False).head(20).to_dict()

    # Save config + norm stats
    with open(os.path.join(args.outdir, 'config.json'), 'w') as f:
        json.dump({
            'expr': args.expr,
            'meta': args.meta,
            'label_scope': args.label_scope,
            'min_per_label': args.min_per_label,
            'epochs': args.epochs,
            'batch': args.batch,
            'emb': args.emb,
            'hidden': args.hidden,
            'lr': args.lr,
            'temperature': args.temperature,
            'p_drop': args.p_drop,
            'noise_std': args.noise_std,
            'device': str(device),
            'seed': args.seed,
            'warmup_frac': args.warmup_frac,
            'ema_decay': args.ema_decay,
            'train_cells': sorted(list(train_filter)) if train_filter else None,
            'eval_cells': sorted(list(eval_filter)) if eval_filter else None,
            'counts_drug': counts_drug,
            'counts_cell': counts_cell,
            'top20_counts_drug_cell': {f"{d}||{c}": int(n) for (d,c), n in counts_combo.items()},
            'genes_ENSG_fraction': float(ens_rate),
        }, f, indent=2)

    np.savez(os.path.join(args.outdir, 'norm_stats.npz'),
             mu=mu, sigma=sigma, genes=np.array(X_gxs.index.values, dtype=object))

    # Train once; existing runs are inspected/predicted through the pipeline.
    enc, proj = train_model(
        X, y, ids, args.emb, args.hidden, args.batch, args.epochs, args.lr, args.outdir, device,
        temperature=args.temperature, p_drop=args.p_drop, noise_std=args.noise_std,
        seed=args.seed, warmup_frac=args.warmup_frac, ema_decay=args.ema_decay)

    # Embed all samples (base encoder output, L2-normalized)
    print('Embedding all samples…')
    dfZ = embed_all(enc, X, ids, device)
    cs = find_col(meta, CAND_SAMPLE)   # sample column in meta (likely 'Column_name')
    cd = find_col(meta, CAND_DRUG)
    try:
        cc = find_col(meta, CAND_CELL)
    except Exception:
        cc = None

    dfZ = dfZ.reset_index()
    dfZ = dfZ.merge(
        meta[[cs, cd] + ([cc] if cc else [])],
        left_on='Column_name', right_on=cs, how='left',
        suffixes=('', '_meta')
    )

    # Keep a single canonical Column_name
    if 'Column_name_meta' in dfZ.columns:
        dfZ = dfZ.drop(columns=['Column_name_meta'])
    if cs in dfZ.columns and cs != 'Column_name':
        dfZ = dfZ.drop(columns=[cs])

    # Standardize label column names
    ren = {cd: 'cmap_name'}
    if cc:
        ren[cc] = 'cell_mfc_name'
    dfZ = dfZ.rename(columns=ren)

    # Optionally restrict rows kept in the saved embeddings to eval cells (purely for convenience)
    if eval_filter and ('cell_mfc_name' in dfZ.columns):
        dfZ_save = dfZ[dfZ['cell_mfc_name'].isin(eval_filter)].copy()
        if dfZ_save.empty:
            dfZ_save = dfZ.copy()  # don't save empty file
    else:
        dfZ_save = dfZ.copy()

    write_df_safe(dfZ_save, os.path.join(args.outdir, 'sample_embeddings.tsv'), sep='\t')
    print('Wrote sample embeddings.')

    # Drug centroids (global) and drug_in_cellline centroids
    print('Computing centroids…')
    zcols = [c for c in dfZ.columns if c.startswith('z_')]
    cent = compute_centroids_global(dfZ, zcols)
    write_df_safe(cent, os.path.join(args.outdir, 'drug_centroids.tsv'), sep='\t')

    cent_dcl = compute_centroids_by_cell(dfZ, zcols)
    write_df_safe(cent_dcl, os.path.join(args.outdir, 'drug_in_cellline_centroids.tsv'), sep='\t')
    print('Wrote centroids.')

    # Eval per cell line (no predictions here)
    print('Evaluating per-drug learnability in latent space…')
    dfZ_simple = dfZ.set_index('Column_name')[zcols]
    eval_learnability_latent(dfZ_simple, meta, os.path.join(args.outdir, 'per_drug_learnability_latent.tsv'),
                             eval_cell_filter=eval_filter)


if __name__ == '__main__':
    main()
