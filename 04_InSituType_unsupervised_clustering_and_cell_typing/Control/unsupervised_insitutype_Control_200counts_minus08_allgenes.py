#!/usr/bin/env python3
# =============================================================================
# unsupervised_insitutype_Control_200counts_minus08_allgenes.py
#   generated 14 Dec 2026 from unsupervised_insitutype_combined_Control_minus08_set1_TAA_and_AAA_200counts_allgenes.py
#   (same clustering code; only the settings of CHUNK 0 differ, plus the flightpath coordinates saved in 01_flightpath/)
# =============================================================================
# Unsupervised InSituType-style clustering of the Control QC-filtered object on its own.
#
# INPUT (QC-filtered Seurat objects, raw counts):
#   Control : QC03_04_05_06_07_08_minus_one_09_200counts  (7 tissue sections expected)
#   The R script Control_Script4_Unsupervised_InSituType_Dec14.R gives the objects with --input (found from config_<slide>.yaml)
#   and the results folder with --output. DATASETS / OUTPUT_DIR below are used only when this script is started by
#   run_unsupervised_insitutype_Control_200counts_minus08_allgenes.sh
# OUTPUT: /Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes
#
# Number of clusters chosen from evidence among N_CANDIDATES = 8, 10, 11, 12, 14, 16, 18.
# The run STOPS (before any clustering) if the object(s) do not hold 7 tissue sections in total
# (EXPECTED_N_SECTIONS; --expected-sections 0 switches the check off).
#
# SMALL OBJECTS (200counts QC can leave few cells): fewer than train + test cells -> all cells split 2:1;
# candidates with < 25 train cells per cluster dropped; UMAP / PCA sizes capped below the number of cells;
# a section with no negative-probe count uses the shared background slope.
#
# UMAP: expression UMAP on 15 PCs with 250 neighbours; InSituType log-likelihood UMAP with 250 neighbours
# (both capped below the number of cells). Coordinate files carry these settings in their names.
#
# IMPORTANT: InSituType exists only as an R package. The clustering is a Python re-implementation of its
# unsupervised algorithm (negative-binomial mixture, per-cell background, size = 10, random starts on
# subsamples -> refinement -> all cells, cohort-specific priors); not bit-identical to the R package.
# The .RDS files are read by a separate `Rscript` call (RStudio is not used).
#
# RESUME VERSION: every output already generated (and complete) is skipped; only what is missing
# is made. Outputs older than their clustering result are remade.
# Slow steps are cached in OUTPUT; re-running the same command resumes.
# =============================================================================
import argparse
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", message=".*n_jobs value.*")
import hashlib
import json
import os
import pickle
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.special import gammaln, logsumexp
from scipy.stats import norm, rankdata, mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D

# =============================================================================
# CHUNK 0: SETTINGS  <- defaults (each can be overridden on the command line)
# =============================================================================
DATASETS = [
    ("Control", "/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/seurat_QC_filtered_removed_QC03_04_05_06_07_08_minus_one_09_200counts.RDS"),
]
OUTPUT_DIR = "/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes"
# QC version each object must come from (checked on the input path; the run stops otherwise)
REQUIRED_QC = {"Control": "QC03_04_05_06_07_08_minus_one_09_200counts"}
REQUIRED_FOLDER = {}                        # no folder rule: the object is the one named by config_<slide>.yaml (checked by its sections)
# tissue sections expected in each object (a different number gives a NOTE per object; EXPECTED_N_SECTIONS stops the run)
EXPECTED_N_SAMPLES = {"Control": 7}
CANONICAL_MARKERS_FILE = ("/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_Canonical_17celltypes_Nov_2026/"
                          "canonical_markers_control.R")
GENE_ALIASES = {"TUSC5": "TRARG1"}          # old symbol -> panel symbol (used only if the old one is not on the panel)
RUN_LABEL = "Control 200counts minus08 (QC03_04_05_06_07_08_minus_one_09_200counts)"   # text in plot titles

N_CANDIDATES = [8, 10, 11, 12, 14, 16, 18]     # ascending; 2 fits each

EVID_TRAIN_CELLS = 20000
EVID_TEST_CELLS = 10000
EVID_SEEDS = [1, 2]
EVID_MIN_Z = 2.0
EVID_MIN_ARI = 0.6
EVID_MIN_DISTINCT = 3
DISTINCT_FOLD = 2.0
DISTINCT_MIN_LEVEL = 0.05

RNA_ASSAY = "RNA"
NEG_ASSAY = "auto"
X_COL, Y_COL, SECTION_COL = "x_slide_mm", "y_slide_mm", "section_id"
CTRL_REGEX = r"^(Neg|SystemControl|FalseCode)"
EXPECTED_N_SECTIONS = 7                    # the run stops if the object(s) hold another number of sections (0 = no check)

USE_COHORTS = True
COHORT_WITHIN_SECTION = True

FAM_LOGFC, FAM_MIN_PCT, PADJ_MAX = 0.25, 0.05, 0.05
PAIRWISE_MAX_CELLS = 2000
UNIQUE_MIN_LOGFC, UNIQUE_MIN_RATIO, TOP_UNIQUE_PLOT = 0.25, 2.0, 15

DOT_CAPS = [5, 7, 10, 12, 15, 18]
DPI = 300
SEED = 42
UMAP_SET = dict(n_variable_features=2000, n_pcs=15, n_neighbors=250)   # expression UMAP: 15 PCs, 250 neighbours
LL_UMAP_NEIGHBORS = 250                                                 # InSituType log-likelihood UMAP: 250 neighbours
PAL28 = ["#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4", "#42D4F4", "#F032E6",
         "#9A6324", "#469990", "#BFEF45", "#800000", "#FFE119", "#000075", "#808000",
         "#FF8FB1", "#A9A9A9", "#005300", "#009FFF", "#C77CFF", "#FF6F61", "#00FFBE",
         "#D4A017", "#7F7FFF", "#8B008B", "#2F4F4F", "#E9967A", "#556B2F", "#FF1493"]

# InSituType defaults used by the re-implementation
IST = dict(size=10, n_starts=10, n_phase1=10000, n_phase2=20000, n_phase3=100000, n_benchmark=10000,
           iters_phase1=15, iters_phase2=40, iters_phase3=5, pct_change_stop=1e-3)


# =============================================================================
# small helpers
# =============================================================================
def msg(*a):
    print(time.strftime("[%H:%M:%S] "), *a, flush=True)


def fmt_n(n):
    return f"{int(n):,}"


def safe_name(x):
    import re
    return re.sub(r"[^A-Za-z0-9]+", "_", str(x))


def mkdir(*p):
    d = os.path.join(*p)
    os.makedirs(d, exist_ok=True)
    return d


def key_hash(obj):
    return hashlib.sha1(pickle.dumps(obj, protocol=4)).hexdigest()


def save_pkl(obj, f):
    tmp = f + ".tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(obj, fh, protocol=4)
    os.replace(tmp, f)


def load_pkl(f):
    if not os.path.exists(f):
        return None
    try:
        with open(f, "rb") as fh:
            return pickle.load(fh)
    except Exception:
        return None


# ---- RESUME: an output is skipped if it already exists, is complete, and is NEWER than the clustering result
# it belongs to (RESUME["ref"] = time of that N's insitutype_unsup_results.pkl). Before the N loop ref is None,
# so the small plots made there (background fit, evidence plot) are always redrawn.
RESUME = {"ref": None}


def have(f, ref=None):
    """True if f is a finished output that can be kept (exists, not empty, newer than the result, readable)."""
    ref = RESUME["ref"] if ref is None else ref
    if ref is not None and "UMAP" in f and RESUME.get("umap_ref"):
        ref = max(ref, RESUME["umap_ref"])
    if ref is None or not os.path.isfile(f) or os.path.getsize(f) == 0:
        return False
    if os.path.getmtime(f) < ref - 1:
        return False                        # made from an older clustering result -> remake
    ext = os.path.splitext(f)[1].lower()
    try:
        if ext in (".png", ".tif", ".tiff"):
            from PIL import Image
            Image.MAX_IMAGE_PIXELS = None
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with Image.open(f) as im:
                    im.load()               # fails on a file cut short (e.g. laptop shut down mid-write)
        elif ext == ".pdf":
            with open(f, "rb") as fh:
                fh.seek(max(0, os.path.getsize(f) - 2048))
                if b"%%EOF" not in fh.read():
                    return False
    except Exception:
        return False
    return True


def savefig(fig, f, dpi=DPI):
    """Skip if already made; otherwise write to a temporary file and rename, so a crash never leaves a broken file."""
    if have(f):
        plt.close(fig)
        return
    ext = os.path.splitext(f)[1].lstrip(".").lower()
    tmp = f + ".part"
    try:
        if ext == "tiff":
            fig.savefig(tmp, dpi=dpi, format="tiff", facecolor="white", bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
        else:
            fig.savefig(tmp, dpi=dpi, format=ext, facecolor="white", bbox_inches="tight")
        os.replace(tmp, f)
    finally:
        plt.close(fig)
        if os.path.exists(tmp):
            os.remove(tmp)


def cluster_letters(n):
    base = [chr(97 + i) for i in range(26)]
    out = []
    i = 0
    while len(out) < n:
        out.append(base[i % 26] * (i // 26 + 1))
        i += 1
    return out


def ink(hexcol):
    r, g, b = to_rgb(hexcol)
    return "white" if 0.299 * r + 0.587 * g + 0.114 * b < 0.55 else "black"


def pal(n):
    if n <= 28:
        return PAL28[:n]
    cm = LinearSegmentedColormap.from_list("p", PAL28)
    return [matplotlib.colors.to_hex(cm(i / max(n - 1, 1))) for i in range(n)]


def ari(a, b):
    from sklearn.metrics import adjusted_rand_score
    return float(adjusted_rand_score(a, b))


# =============================================================================
# STEP 0: export the Seurat object with a separate Rscript call
# =============================================================================
R_EXPORT = r'''
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; od <- args[2]; markers_file <- args[3]; rna <- args[4]; neg <- args[5]
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
message("reading ", input)
obj <- readRDS(input)
if (!inherits(obj, "Seurat")) stop("INPUT is a ", paste(class(obj), collapse = "/"), ", not a Seurat object")
if (length(obj@images)) obj@images <- list()
assays <- SeuratObject::Assays(obj)
message("Assays: ", paste(assays, collapse = ", "))
if (neg == "auto") {
  neg <- grep("neg", assays, ignore.case = TRUE, value = TRUE)
  if (length(neg) != 1) stop("set --neg-assay by hand; assays: ", paste(assays, collapse = ", "))
}
if (!rna %in% assays) stop("RNA assay '", rna, "' not in the object")
nl <- tryCatch(length(SeuratObject::Layers(obj[[rna]], search = "counts")), error = function(e) 1L)
if (nl > 1) obj <- SeuratObject::JoinLayers(obj, assay = rna)
getc <- function(a) tryCatch(SeuratObject::LayerData(obj, assay = a, layer = "counts"),
                             error = function(e) SeuratObject::GetAssayData(obj, assay = a, slot = "counts"))
m <- as(as(getc(rna), "CsparseMatrix"), "dgCMatrix")
negmean <- Matrix::colMeans(getc(neg))[colnames(m)]
if (anyNA(negmean)) stop("negative-probe cells differ from RNA cells")
writeBin(as.integer(m@i), file.path(od, "rna_i.bin"), size = 4)
writeBin(as.integer(m@p), file.path(od, "rna_p.bin"), size = 4)
writeBin(as.numeric(m@x), file.path(od, "rna_x.bin"), size = 8)
writeLines(rownames(m), file.path(od, "genes.txt"))
writeLines(colnames(m), file.path(od, "cells.txt"))
writeLines(as.character(dim(m)), file.path(od, "dim.txt"))
write.csv(data.frame(cell_id_export = colnames(m), negmean = as.numeric(negmean)), file.path(od, "negmean.csv"), row.names = FALSE)
md <- obj[[]]
md <- data.frame(cell_id_export = rownames(md), md, check.names = FALSE)
write.csv(md, file.path(od, "metadata.csv"), row.names = FALSE)
env <- new.env(); source(markers_file, local = env)
if (!exists("canonical_markers", envir = env)) stop("canonical_markers not defined in ", markers_file)
cm <- get("canonical_markers", envir = env)
write.csv(data.frame(cell_type = rep(names(cm), lengths(cm)), gene = unlist(cm, use.names = FALSE)),
          file.path(od, "canonical_markers.csv"), row.names = FALSE)
writeLines(neg, file.path(od, "neg_assay.txt"))
writeLines(c(input, as.character(file.info(input)$mtime)), file.path(od, "DONE"))
message("export done")
'''


def find_rscript(user):
    if user and shutil.which(user):
        return shutil.which(user)
    for c in ["Rscript", "/usr/local/bin/Rscript", "/opt/homebrew/bin/Rscript",
              "/Library/Frameworks/R.framework/Resources/bin/Rscript"]:
        if shutil.which(c) or os.path.exists(c):
            return shutil.which(c) or c
    sys.exit("Rscript not found. Give its path with --rscript (e.g. /Library/Frameworks/R.framework/Resources/bin/Rscript)")


def export_rds(a, rds, od):
    od = mkdir(od)
    done = os.path.join(od, "DONE")
    mtime_now = str(os.path.getmtime(rds))
    stamp = os.path.join(od, "input_mtime.txt")
    if os.path.exists(done) and os.path.exists(stamp) and open(stamp).read().strip() == mtime_now \
            and open(done).read().splitlines()[0] == rds:
        msg("using the existing export in", od)
        return od
    msg("exporting the Seurat object with Rscript (separate R process; RStudio is not used) ...")
    rs = os.path.join(od, "export.R")
    with open(rs, "w") as fh:
        fh.write(R_EXPORT)
    cmd = [find_rscript(a.rscript), rs, rds, od, a.markers, a.rna_assay, a.neg_assay]
    r = subprocess.run(cmd)
    if r.returncode != 0 or not os.path.exists(done):
        sys.exit("Rscript export failed (see the R messages above)")
    with open(stamp, "w") as fh:
        fh.write(mtime_now)
    return od


def load_export(od):
    G, N = [int(v) for v in open(os.path.join(od, "dim.txt")).read().split()]
    i = np.fromfile(os.path.join(od, "rna_i.bin"), dtype="<i4")
    p = np.fromfile(os.path.join(od, "rna_p.bin"), dtype="<i4")
    x = np.fromfile(os.path.join(od, "rna_x.bin"), dtype="<f8")
    genes = open(os.path.join(od, "genes.txt")).read().splitlines()
    cells = open(os.path.join(od, "cells.txt")).read().splitlines()
    m = sp.csc_matrix((x, i, p), shape=(G, N))
    counts = m.T.tocsr()                                         # cells x genes
    neg = pd.read_csv(os.path.join(od, "negmean.csv")).set_index("cell_id_export")["negmean"]
    md = pd.read_csv(os.path.join(od, "metadata.csv"), low_memory=False).set_index("cell_id_export")
    md.index = md.index.astype(str)
    neg.index = neg.index.astype(str)
    cm = pd.read_csv(os.path.join(od, "canonical_markers.csv"))
    neg_assay = open(os.path.join(od, "neg_assay.txt")).read().strip()
    return counts, np.array(genes), np.array(cells), neg, md, cm, neg_assay


# =============================================================================
# InSituType (unsupervised) re-implementation
# =============================================================================
def _ll_chunk(Xc, P, Psum, bg, r, logr):
    """NB log-likelihood of each cell (rows of Xc) under each profile (columns of P);
    mean = s * profile + bg, s = rowSums(pmax(x - bg, 0)) / sum(profile) (as InSituType::lldist)."""
    n_c, G = Xc.shape
    K = P.shape[1]
    nnz = np.diff(Xc.indptr)
    rows = np.repeat(np.arange(n_c), nnz)
    cols, d = Xc.indices, Xc.data
    tot = np.bincount(rows, d, minlength=n_c)
    num = tot - nnz * bg
    S = num[:, None] / Psum[None, :]
    S = np.where(S > 0, S, tot[:, None] / Psum[None, :])
    const = np.bincount(rows, gammaln(d + r) - gammaln(r) - gammaln(d + 1), minlength=n_c) + G * r * logr
    out = np.empty((n_c, K))
    for k in range(K):
        mu = S[:, k:k + 1] * P[None, :, k] + bg[:, None]
        mu += r
        np.log(mu, out=mu)
        dense = -r * mu.sum(1)
        mu_nz = S[rows, k] * P[cols, k] + bg[rows]
        spt = np.bincount(rows, d * (np.log(mu_nz) - np.log(r + mu_nz)), minlength=n_c)
        out[:, k] = const + dense + spt
    return out


def nb_loglik(X, P, bg, size=10, n_jobs=None, chunk=1000):
    """X: cells x genes CSR (float), P: genes x K, bg: per-cell background. Returns cells x K."""
    P = np.maximum(np.asarray(P, float), 0)
    Psum = np.maximum(P.sum(0), 1e-12)
    r = float(size)
    logr = np.log(r)
    n = X.shape[0]
    starts = list(range(0, n, chunk))
    n_jobs = n_jobs or max(1, (os.cpu_count() or 2) - 1)

    def run(s0):
        e = min(s0 + chunk, n)
        return _ll_chunk(X[s0:e], P, Psum, bg[s0:e], r, logr)
    if n_jobs == 1 or len(starts) == 1:
        parts = [run(s) for s in starts]
    else:
        with ThreadPoolExecutor(n_jobs) as ex:
            parts = list(ex.map(run, starts))
    return np.vstack(parts)


def estimate_profiles(X, clust, K, bg, prev=None):
    """mean background-subtracted expression of each cluster, on the scale of an average cell."""
    tot = np.asarray(X.sum(1)).ravel()
    s = tot / tot.mean()
    s = np.where(s > 0, s, 1.0)
    Xs = sp.diags(1.0 / s) @ X
    ind = sp.csr_matrix((np.ones(len(clust)), (clust, np.arange(len(clust)))), shape=(K, len(clust)))
    sums = np.asarray((ind @ Xs).todense())                                  # K x G
    nk = np.bincount(clust, minlength=K).astype(float)
    bgs = np.bincount(clust, bg / s, minlength=K)
    with np.errstate(invalid="ignore", divide="ignore"):
        prof = np.maximum((sums - bgs[:, None]) / nk[:, None], 0).T          # G x K
    empty = nk == 0
    if empty.any():
        if prev is not None:
            prof[:, empty] = prev[:, empty]
        else:
            prof[:, empty] = prof[:, ~empty].mean(1, keepdims=True)
    return prof


def cohort_log_prior(probs, coh, n_coh):
    K = probs.shape[1]
    pr = np.zeros((n_coh, K))
    np.add.at(pr, coh, probs)
    pr = pr / np.maximum(pr.sum(1, keepdims=True), 1e-12)
    return np.log(np.maximum(pr, 1e-5))


def posterior(ll, logprior_rows):
    lp = ll + logprior_rows
    lp -= lp.max(1, keepdims=True)
    p = np.exp(lp)
    return p / p.sum(1, keepdims=True)


def nbclust(X, P, bg, coh, n_coh, max_iters, size, n_jobs, logprior=None, log=None):
    K = P.shape[1]
    if logprior is None:
        logprior = np.full((n_coh, K), -np.log(K))
    clust = None
    for it in range(max_iters):
        ll = nb_loglik(X, P, bg, size, n_jobs)
        probs = posterior(ll, logprior[coh])
        new = probs.argmax(1)
        changed = 1.0 if clust is None else float(np.mean(new != clust))
        clust = new
        P = estimate_profiles(X, clust, K, bg, prev=P)
        logprior = cohort_log_prior(probs, coh, n_coh)
        if log:
            log(f"    iter {it + 1}: {100 * changed:.2f}% cells changed cluster")
        if it > 0 and changed < IST["pct_change_stop"]:
            break
    return P, clust, logprior


def insitutype_unsup(X, bg, n_clusts, cohort=None, seed=1, n_jobs=None, verbose=True):
    """Unsupervised InSituType-style clustering. Returns dict(clust letters, prob, logliks, profiles, lv)."""
    rng = np.random.default_rng(seed)
    n = X.shape[0]
    if cohort is None:
        coh = np.zeros(n, int)
        n_coh = 1
    else:
        _, coh = np.unique(np.asarray(cohort), return_inverse=True)
        n_coh = coh.max() + 1
    size = IST["size"]
    log = (lambda s: msg(s)) if verbose else None
    K = n_clusts
    # phase 1: random starts on subsamples, best start by log-likelihood of benchmark cells
    bench = rng.choice(n, min(IST["n_benchmark"], n), replace=False)
    best, best_score = None, -np.inf
    for st in range(IST["n_starts"]):
        sub = np.sort(rng.choice(n, min(IST["n_phase1"], n), replace=False))
        init = rng.integers(0, K, len(sub))
        P0 = estimate_profiles(X[sub], init, K, bg[sub])
        P, _, lpri = nbclust(X[sub], P0, bg[sub], coh[sub], n_coh, IST["iters_phase1"], size, n_jobs)
        llb = nb_loglik(X[bench], P, bg[bench], size, n_jobs)
        score = float(logsumexp(llb + lpri[coh[bench]], axis=1).sum())
        if verbose:
            msg(f"  start {st + 1}/{IST['n_starts']}: benchmark log-lik {score:,.0f}")
        if score > best_score:
            best, best_score = (P, lpri), score
    P, lpri = best
    # phase 2 and 3: refine on larger subsamples
    sub = np.sort(rng.choice(n, min(IST["n_phase2"], n), replace=False))
    if verbose:
        msg(f"  phase 2 on {fmt_n(len(sub))} cells")
    P, _, lpri = nbclust(X[sub], P, bg[sub], coh[sub], n_coh, IST["iters_phase2"], size, n_jobs, lpri, log)
    if n > IST["n_phase2"]:
        sub = np.sort(rng.choice(n, min(IST["n_phase3"], n), replace=False))
        if verbose:
            msg(f"  phase 3 on {fmt_n(len(sub))} cells")
        P, _, lpri = nbclust(X[sub], P, bg[sub], coh[sub], n_coh, IST["iters_phase3"], size, n_jobs, lpri, log)
    # classify all cells
    if verbose:
        msg(f"  classifying all {fmt_n(n)} cells")
    ll = nb_loglik(X, P, bg, size, n_jobs)
    probs = posterior(ll, lpri[coh])
    cl = probs.argmax(1)
    used = np.unique(cl)
    letters = np.array(cluster_letters(K))
    profiles = estimate_profiles(X, cl, K, bg, prev=P)
    return dict(clust=letters[cl], prob=probs.max(1), probs=probs[:, used], logliks=ll[:, used],
                profiles=profiles[:, used], lv=list(letters[used]), profiles_used_for_ll=P[:, used])


# =============================================================================
# cohorts (InSituType::fastCohorting equivalent: Gaussian mixture on the stains + area)
# =============================================================================
def fast_cohorting(mat, gaussian_transform, seed):
    from sklearn.mixture import GaussianMixture
    m = np.asarray(mat, float).copy()
    if gaussian_transform:
        for j in range(m.shape[1]):
            m[:, j] = norm.ppf(rankdata(m[:, j]) / (len(m) + 1))
    n_coh = int(max(2, min(round(len(m) / 500), 25)))
    rng = np.random.default_rng(seed)
    sub = rng.choice(len(m), min(len(m), 20000), replace=False)
    gm = GaussianMixture(n_components=n_coh, covariance_type="diag", random_state=seed, n_init=1, max_iter=200)
    gm.fit(m[sub])
    return np.array([f"c{v + 1}" for v in gm.predict(m)])


# =============================================================================
# markers: Seurat-style Wilcoxon (normal approximation with continuity + tie correction)
# =============================================================================
def seurat_logfc(sum_expm1_1, n1, sum_expm1_2, n2):
    return np.log2(sum_expm1_1 / n1 + 1) - np.log2(sum_expm1_2 / n2 + 1)


def wilcox_one_vs_rest(D_csc, codes, K):
    """For every gene (column of D_csc, log-normalised, cells x genes) and every cluster k:
    two-sided Wilcoxon p-value of cluster k vs all other cells. Returns K x G array."""
    n, G = D_csc.shape
    n1 = np.bincount(codes, minlength=K).astype(float)
    n2 = n - n1
    pv = np.ones((K, G))
    for g in range(G):
        a, b = D_csc.indptr[g], D_csc.indptr[g + 1]
        idx, val = D_csc.indices[a:b], D_csc.data[a:b]
        nnz = b - a
        n0 = n - nnz
        if nnz == 0:
            continue
        rk = rankdata(val) + n0
        nz_k = np.bincount(codes[idx], minlength=K)
        R1 = (n1 - nz_k) * (n0 + 1) / 2.0 + np.bincount(codes[idx], rk, minlength=K)
        _, tc = np.unique(val, return_counts=True)
        T = float(np.sum(tc.astype(float) ** 3 - tc)) + (float(n0) ** 3 - n0)
        U = R1 - n1 * (n1 + 1) / 2.0
        mu = n1 * n2 / 2.0
        sig = np.sqrt(n1 * n2 / 12.0 * ((n + 1) - T / (n * (n - 1))))
        with np.errstate(invalid="ignore", divide="ignore"):
            z = (U - mu - 0.5 * np.sign(U - mu)) / sig
        p = 2 * norm.sf(np.abs(z))
        pv[:, g] = np.where(np.isfinite(p), p, 1.0)
    return pv


def find_all_markers(D, codes, lv, genes, logfc_thr, min_pct, n_features_total):
    """FindAllMarkers(only.pos = TRUE, test.use = 'wilcox') equivalent."""
    K = len(lv)
    n = D.shape[0]
    ind = sp.csr_matrix((np.ones(n), (codes, np.arange(n))), shape=(K, n))
    E = D.copy()
    E.data = np.expm1(E.data)
    sumE = np.asarray((ind @ E).todense())
    B = D.copy()
    B.data = np.ones_like(B.data)
    nzc = np.asarray((ind @ B).todense())
    n1 = np.bincount(codes, minlength=K).astype(float)
    totE, totN = sumE.sum(0), nzc.sum(0)
    msg("  Wilcoxon tests (each cluster vs all other cells) ...")
    pv = wilcox_one_vs_rest(D.tocsc(), codes, K)
    rows = []
    for k in range(K):
        n2 = n - n1[k]
        fc = seurat_logfc(sumE[k], n1[k], totE - sumE[k], n2)
        p1 = np.round(nzc[k] / n1[k], 3)
        p2 = np.round((totN - nzc[k]) / n2, 3)
        keep = (np.maximum(p1, p2) >= min_pct) & (fc >= logfc_thr)
        df = pd.DataFrame(dict(p_val=pv[k, keep], avg_log2FC=fc[keep], **{"pct.1": p1[keep], "pct.2": p2[keep]}))
        df["p_val_adj"] = np.minimum(1.0, df.p_val * n_features_total)
        df["cluster"] = lv[k]
        df["gene"] = genes[keep]
        rows.append(df.sort_values(["p_val", "avg_log2FC"], ascending=[True, False]))
    return pd.concat(rows, ignore_index=True)


def find_markers_pair(D, mask1, mask2, gidx, rng, max_cells, n_features_total):
    i1, i2 = np.where(mask1)[0], np.where(mask2)[0]
    if len(i1) > max_cells:
        i1 = np.sort(rng.choice(i1, max_cells, replace=False))
    if len(i2) > max_cells:
        i2 = np.sort(rng.choice(i2, max_cells, replace=False))
    A = D[i1][:, gidx].toarray()
    B = D[i2][:, gidx].toarray()
    with np.errstate(invalid="ignore"):
        p = mannwhitneyu(A, B, alternative="two-sided", method="asymptotic", use_continuity=True, axis=0).pvalue
    p = np.where(np.isfinite(p), p, 1.0)
    fc = seurat_logfc(np.expm1(A).sum(0), len(i1), np.expm1(B).sum(0), len(i2))
    return pd.DataFrame({"p_val": p, "avg_log2FC": fc, "pct.1": np.round((A > 0).mean(0), 3),
                         "pct.2": np.round((B > 0).mean(0), 3),
                         "p_val_adj": np.minimum(1.0, p * n_features_total)})


# =============================================================================
# plots
# =============================================================================
def scatter_ax(ax, x, y, c, s=0.3, alpha=1.0):
    ax.scatter(x, y, c=c, s=s, alpha=alpha, linewidths=0, rasterized=True)


def legend_handles(lv, cols, counts):
    return [Line2D([0], [0], marker="o", color="w", markerfacecolor=cols[k], markersize=7,
                   label=f"{k} (n = {fmt_n(counts[k])})") for k in lv]


def map_all(x, y, cl, cols, lv, title, f):
    if have(f):
        return
    rng = np.random.default_rng(SEED)
    o = rng.permutation(len(x))
    fig, ax = plt.subplots(figsize=(13, 10))
    scatter_ax(ax, x[o], y[o], [cols[c] for c in cl[o]], s=0.4, alpha=0.5)
    counts = pd.Series(cl).value_counts()
    for k in lv:
        m = cl == k
        cx, cy = np.median(x[m]), np.median(y[m])
        ax.scatter([cx], [cy], s=260, c=cols[k], edgecolors="white", linewidths=1.5, zorder=3)
        ax.text(cx, cy, k, ha="center", va="center", color=ink(cols[k]), fontweight="bold", zorder=4)
    ax.legend(handles=legend_handles(lv, cols, counts), title="Cluster", loc="center left",
              bbox_to_anchor=(1.0, 0.5), frameon=False, prop={"weight": "bold"})
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontweight="bold", loc="left")
    savefig(fig, f)


def map_grid(x, y, cl, cols, lv, title, f):
    if have(f):
        return
    nc = int(np.ceil(np.sqrt(len(lv))))
    nr = int(np.ceil(len(lv) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.2 * nc + 1, 3.4 * nr + 1), squeeze=False)
    rng = np.random.default_rng(SEED)
    bgi = rng.choice(len(x), min(len(x), 20000), replace=False)
    counts = pd.Series(cl).value_counts()
    for ax in axs.ravel():
        ax.axis("off")
    for i, k in enumerate(lv):
        ax = axs.ravel()[i]
        scatter_ax(ax, x[bgi], y[bgi], "#E0E0E0", s=0.1)
        m = cl == k
        scatter_ax(ax, x[m], y[m], cols[k], s=0.3, alpha=0.8)
        ax.set_aspect("equal")
        ax.set_title(f"{k}  (n = {fmt_n(counts[k])})", fontweight="bold", fontsize=10)
    fig.suptitle(title, fontweight="bold", x=0.02, ha="left")
    savefig(fig, f)


def map_focus(x, y, cl, k, title, f):
    if have(f):
        return
    m = cl == k
    fig, ax = plt.subplots(figsize=(10, 9))
    scatter_ax(ax, x[~m], y[~m], "#D9D9D9", s=0.15)
    scatter_ax(ax, x[m], y[m], "#E41A1C", s=0.5, alpha=0.8)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"{title}\ncluster {k}: {fmt_n(m.sum())} of {fmt_n(len(m))} cells ({100 * m.mean():.1f}%)",
                 fontweight="bold", loc="left")
    savefig(fig, f)


BWR = LinearSegmentedColormap.from_list("bwr2", ["#2166AC", "white", "#B2182B"])


def heat_z(avg, rows, cols_cl, title, stem, out_dir, zmax=2.5):
    """rows: DataFrame gene, gene_set, set_col (avg: DataFrame genes x clusters of mean log expression)."""
    if have(os.path.join(out_dir, stem + ".tiff")) and have(os.path.join(out_dir, stem + "_gene_names.pdf")):
        return
    mkdir(out_dir)
    rows = rows[rows.gene.isin(avg.index)].reset_index(drop=True)
    if not len(rows):
        msg("heatmap skipped (no genes):", stem)
        return
    m = avg.loc[rows.gene.values].values
    sd = m.std(1, ddof=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (m - m.mean(1, keepdims=True)) / sd
    z = np.clip(np.nan_to_num(z), -zmax, zmax)
    pd.concat([rows[["gene", "gene_set"]], pd.DataFrame(np.round(m, 4), columns=avg.columns)], axis=1) \
        .to_csv(os.path.join(out_dir, stem + "_mean_logexpr.csv"), index=False)
    pd.concat([rows[["gene", "gene_set"]], pd.DataFrame(np.round(z, 3), columns=avg.columns)], axis=1) \
        .to_csv(os.path.join(out_dir, stem + "_zscore.csv"), index=False)
    nr, nc = z.shape
    for ext, show in ((".tiff", nr <= 150), ("_gene_names.pdf", True)):
        ch = 0.13 if show else 0.03
        h = max(3.0, nr * ch + 2.0)
        w = max(4.0, nc * 0.32 + 3.5)
        fig = plt.figure(figsize=(w, h))
        ax = fig.add_axes([0.25, 1.2 / h, 0.6 * (nc * 0.32) / (w - 1.5) + 0.0, 1 - 2.0 / h])
        ax.imshow(z, aspect="auto", cmap=BWR, vmin=-zmax, vmax=zmax, interpolation="nearest")
        ax.set_xticks(range(nc))
        ax.set_xticklabels(avg.columns, fontsize=8, fontweight="bold")
        ax.xaxis.tick_top()
        if show:
            ax.set_yticks(range(nr))
            ax.set_yticklabels(rows.gene, fontsize=6)
        else:
            ax.set_yticks([])
        # gene-set bar
        bpos = ax.get_position()
        bar = fig.add_axes([bpos.x0 - 0.02 - (0.08 if show else 0), bpos.y0, 0.015, bpos.height])
        setcols = [to_rgb(c) for c in rows.set_col]
        bar.imshow(np.array(setcols)[:, None, :], aspect="auto", interpolation="nearest")
        bar.axis("off")
        cbar = fig.add_axes([bpos.x0, bpos.y1 + 0.35 / h, bpos.width, 0.12 / h])
        cbar.imshow(np.array([to_rgb(cols_cl[c]) for c in avg.columns])[None, :, :], aspect="auto")
        cbar.axis("off")
        brk = np.where(rows.gene_set.values[1:] != rows.gene_set.values[:-1])[0]
        for b in brk:
            ax.axhline(b + 0.5, color="black", lw=0.8)
        sets = rows.drop_duplicates("gene_set")
        hs = [Line2D([0], [0], marker="s", color="w", markerfacecolor=c, markersize=7, label=s)
              for s, c in zip(sets.gene_set, sets.set_col)]
        if len(hs) <= 30:
            ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.02, 1), fontsize=6, frameon=False)
        fig.suptitle(title, fontsize=8, fontweight="bold")
        sm = plt.cm.ScalarMappable(cmap=BWR, norm=plt.Normalize(-zmax, zmax))
        cax = fig.add_axes([0.92, 0.05, 0.015, 0.15])
        fig.colorbar(sm, cax=cax)
        savefig(fig, os.path.join(out_dir, stem + ext))


def dot_plot(DOT, genes, lv, cap, title, sub, f):
    """DOT = dict(avg_expm1: DataFrame genes x clusters, pct: DataFrame genes x clusters)."""
    if have(f) and have(f.replace(".tiff", "_values.csv")):
        return
    genes = [g for g in dict.fromkeys(genes) if g in DOT["pct"].index]
    if not genes:
        msg("dot plot skipped (no genes on panel):", os.path.basename(f))
        return
    avg = DOT["avg_expm1"].loc[genes, lv].values
    la = np.log1p(avg)
    with np.errstate(invalid="ignore", divide="ignore"):
        zs = (la - la.mean(1, keepdims=True)) / la.std(1, ddof=1, keepdims=True)
    zs = np.clip(np.nan_to_num(zs), -2.5, 2.5)
    pct = 100 * DOT["pct"].loc[genes, lv].values
    G, K = len(genes), len(lv)
    w, h = max(8, 0.28 * G + 4), max(6, 0.35 * K + 3)
    fig, ax = plt.subplots(figsize=(w, h))
    xx, yy = np.meshgrid(np.arange(G), np.arange(K), indexing="ij")
    smax = 110
    sizes = np.clip(pct, 0, cap) / cap * smax
    sc = ax.scatter(xx.ravel(), yy.ravel(), s=sizes.ravel(), c=zs.ravel(), cmap=LinearSegmentedColormap.from_list(
        "d", ["#2166AC", "#D9D9D9", "#B2182B"]), vmin=-2.5, vmax=2.5, edgecolors="none")
    ax.set_xticks(range(G))
    ax.set_xticklabels(genes, rotation=90, fontsize=8)
    ax.set_yticks(range(K))
    ax.set_yticklabels(lv)
    ax.set_xlim(-0.7, G - 0.3)
    ax.set_ylim(-0.7, K - 0.3)
    ax.set_xlabel("Gene")
    ax.set_ylabel("InSituType cluster")
    ax.set_title(f"{title}\n{sub}", loc="left", fontsize=9, fontweight="bold")
    cb = fig.colorbar(sc, ax=ax, fraction=0.03, pad=0.01)
    cb.set_label("Average expression\n(scaled z, per gene)", fontsize=8)
    hs = [plt.scatter([], [], s=v / cap * smax, c="grey") for v in np.linspace(cap / 4, cap, 4)]
    ax.legend(hs, [f"{v:g}" for v in np.linspace(cap / 4, cap, 4)], title=f"Percent expressed\n(>= {cap}% = max size)",
              loc="upper left", bbox_to_anchor=(1.12, 1), frameon=False, fontsize=8, title_fontsize=8)
    savefig(fig, f)
    pd.DataFrame({"avg.exp": avg.ravel(), "pct.exp": pct.ravel(), "features.plot": np.repeat(genes, K),
                  "id": np.tile(lv, G), "avg.exp.scaled": zs.ravel()}).to_csv(f.replace(".tiff", "_values.csv"), index=False)


def plain_heatmap(M, row_labels, col_labels, title, f, cmap, show_rows, cluster=True, numbers=False, vmin=None,
                  vmax=None, w=9, h=10, fontsize_row=4):
    if have(f):
        return
    from scipy.cluster.hierarchy import linkage, leaves_list
    ro, co = np.arange(M.shape[0]), np.arange(M.shape[1])
    if cluster and M.shape[0] > 2:
        ro = leaves_list(linkage(M, "complete"))
    if cluster and M.shape[1] > 2:
        co = leaves_list(linkage(M.T, "complete"))
    Mm = M[ro][:, co]
    fig, ax = plt.subplots(figsize=(w, h))
    im = ax.imshow(Mm, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks(range(len(co)))
    ax.set_xticklabels(np.array(col_labels)[co], fontweight="bold")
    if show_rows:
        ax.set_yticks(range(len(ro)))
        ax.set_yticklabels(np.array(row_labels)[ro], fontsize=fontsize_row)
    else:
        ax.set_yticks([])
    if numbers:
        for i in range(Mm.shape[0]):
            for j in range(Mm.shape[1]):
                ax.text(j, i, f"{Mm[i, j]:.2f}", ha="center", va="center", fontsize=6)
    fig.colorbar(im, ax=ax, fraction=0.03)
    ax.set_title(title, fontsize=9, fontweight="bold")
    savefig(fig, f)


# =============================================================================
# expression UMAP (Seurat: vst variable genes -> scale -> PCA -> UMAP)
# =============================================================================
def expression_umap(counts, D, n_var, n_pcs, n_neighbors, seed):
    import umap
    from sklearn.decomposition import PCA
    n = counts.shape[0]
    C = counts.tocsc()
    mean = np.asarray(C.mean(0)).ravel()
    sq = np.asarray(C.multiply(C).mean(0)).ravel()
    var = (sq - mean ** 2) * n / (n - 1)
    ok = (mean > 0) & (var > 0)
    lm, lv_ = np.log10(mean[ok]), np.log10(var[ok])
    try:
        from statsmodels.nonparametric.smoothers_lowess import lowess
        fit = lowess(lv_, lm, frac=0.3, return_sorted=False)
    except Exception:
        fit = np.polyval(np.polyfit(lm, lv_, 2), lm)
    sd_exp = np.full(len(mean), np.nan)
    sd_exp[ok] = np.sqrt(10 ** fit)
    clipv = np.sqrt(n)
    std_var = np.zeros(len(mean))
    for g in np.where(ok)[0]:
        a, b = C.indptr[g], C.indptr[g + 1]
        zv = np.minimum((C.data[a:b] - mean[g]) / sd_exp[g], clipv)
        z0 = -mean[g] / sd_exp[g]
        n0 = n - (b - a)
        s1 = zv.sum() + n0 * z0
        s2 = (zv ** 2).sum() + n0 * z0 ** 2
        std_var[g] = (s2 - s1 ** 2 / n) / (n - 1)
    feats = np.argsort(-std_var)[:n_var]
    Xd = D[:, feats].toarray().astype(np.float32)
    Xd -= Xd.mean(0)
    sd = Xd.std(0, ddof=1)
    sd[sd == 0] = 1
    Xd /= sd
    np.clip(Xd, None, 10, out=Xd)
    n_pcs = int(max(2, min(n_pcs, Xd.shape[0] - 1, Xd.shape[1])))
    pcs = PCA(n_components=n_pcs, svd_solver="full" if Xd.shape[0] < 500 else "randomized", random_state=seed).fit_transform(Xd)
    del Xd
    try:
        return umap.UMAP(n_neighbors=int(max(2, min(n_neighbors, pcs.shape[0] - 1))), min_dist=0.3, metric="cosine",
                         random_state=seed).fit_transform(pcs)
    except Exception as e:
        msg(f"NOTE: UMAP failed ({e}); PC1 / PC2 used instead")
        return pcs[:, :2]


def flightpath_layout(probs, profiles, seed):
    """InSituType-style flightpath: clusters placed by similarity of their profiles, each cell at the
    probability-weighted mean of the cluster positions (+ jitter that grows with uncertainty)."""
    from sklearn.manifold import MDS
    K = probs.shape[1]
    lp = np.log1p(np.maximum(profiles, 0))
    cc = np.corrcoef(lp.T) if K > 1 else np.ones((1, 1))
    dist = np.clip(1 - cc, 0, None)
    np.fill_diagonal(dist, 0)
    clustpos = MDS(n_components=2, dissimilarity="precomputed", random_state=seed, n_init=4).fit_transform(dist) \
        if K > 2 else np.array([[0, 0], [1, 0]])[:K]
    clustpos = clustpos / (np.std(clustpos) + 1e-9)
    rng = np.random.default_rng(seed)
    conf = probs.max(1)
    cellpos = probs @ clustpos + rng.normal(0, 1, (len(probs), 2)) * (0.05 + 0.25 * (1 - conf))[:, None]
    return cellpos, clustpos, conf


# =============================================================================
# main
# =============================================================================
def parse_args():
    ap = argparse.ArgumentParser(description=f"Unsupervised InSituType-style clustering, all genes: {RUN_LABEL}")
    ap.add_argument("--input", action="append", default=None, metavar="LABEL=PATH",
                    help="replace the inputs: one or more LABEL=path/to/object.RDS (repeat the option)")
    ap.add_argument("--output", default=OUTPUT_DIR, help="results folder")
    ap.add_argument("--markers", default=CANONICAL_MARKERS_FILE, help="R file defining canonical_markers")
    ap.add_argument("--label", default=RUN_LABEL, help="text used in plot titles")
    ap.add_argument("--rscript", default=None, help="path to Rscript if it is not found automatically")
    ap.add_argument("--rna-assay", default=RNA_ASSAY)
    ap.add_argument("--neg-assay", default=NEG_ASSAY)
    ap.add_argument("--n-candidates", default=",".join(map(str, N_CANDIDATES)))
    ap.add_argument("--n-override", type=int, default=None, help="skip the evidence step and use this n")
    ap.add_argument("--extra-n", default="", help="also make full outputs for these n, e.g. 14,16")
    ap.add_argument("--train-cells", type=int, default=EVID_TRAIN_CELLS)
    ap.add_argument("--test-cells", type=int, default=EVID_TEST_CELLS)
    ap.add_argument("--expected-sections", type=int, default=EXPECTED_N_SECTIONS, help="0 = no check")
    ap.add_argument("--no-cohorts", action="store_true")
    ap.add_argument("--threads", type=int, default=None, help="CPU threads (default: all but one)")
    ap.add_argument("--check-only", action="store_true", help="export, show the sections of each object, then stop")
    ap.add_argument("--export-dir", default=None, help=argparse.SUPPRESS)   # testing: skip Rscript
    return ap.parse_args()


def main():
    a = parse_args()
    if a.input:
        datasets = []
        for v in a.input:
            if "=" not in v:
                sys.exit(f"--input must be LABEL=PATH, got: {v}")
            lab, p = v.split("=", 1)
            datasets.append((lab.strip(), p.strip()))
    else:
        datasets = list(DATASETS)
    datasets = [(lab, os.path.abspath(os.path.expanduser(p))) for lab, p in datasets]
    if len({lab for lab, _ in datasets}) != len(datasets):
        sys.exit("dataset labels must be different")
    for lab, p in datasets:
        if lab.lower() == "control" and "minus_one" not in os.path.basename(p):
            sys.exit(f"Control must be the QC ..._08_minus_one_09_200counts object, got: {p}")
        parts_p = p.split(os.sep)
        if lab in REQUIRED_QC and REQUIRED_QC[lab] not in parts_p:
            sys.exit(f"{lab} must come from a {REQUIRED_QC[lab]} folder, got: {p}")
        if lab in REQUIRED_FOLDER and REQUIRED_FOLDER[lab] not in parts_p:
            sys.exit(f"{lab} must come from the {REQUIRED_FOLDER[lab]} folder, got: {p}")
    a.input = "; ".join(f"{lab}={p}" for lab, p in datasets)
    a.output, a.markers = (os.path.expanduser(p) for p in (a.output, a.markers))
    n_candidates = sorted(int(v) for v in a.n_candidates.split(",") if v.strip())
    extra_n = [int(v) for v in a.extra_n.split(",") if v.strip()]
    run_label = a.label
    nj = a.threads
    a.output, a.markers = (os.path.abspath(p) for p in (a.output, a.markers))
    mkdir(a.output)
    # work inside the output folder: numba (used by UMAP) needs a valid current directory, and crashes with
    # "FileNotFoundError ... abspath" if the folder the script was started from is not reachable any more
    os.chdir(a.output)
    os.environ.setdefault("NUMBA_CACHE_DIR", mkdir(a.output, "_numba_cache"))
    try:
        import umap  # noqa: F401  (load it now, so a broken install fails in seconds, not after hours)
    except Exception as e:
        sys.exit(f"could not load umap-learn ({type(e).__name__}: {e}). Try: pip install --upgrade umap-learn numba")
    msg("OUTPUT:", a.output)

    # ------------------------------------------------------------- CHUNK 2: read + check
    if not a.export_dir:
        for lab, f in datasets:
            if not os.path.exists(f):
                sys.exit(f"input RDS for {lab} not found: {f}")
        if not os.path.exists(a.markers):
            sys.exit(f"--markers not found: {a.markers}")
    multi = len(datasets) > 1
    parts = []
    sec_log = []
    for lab, f in datasets:
        msg(f"dataset {lab}: {f}")
        od = os.path.join(a.export_dir, lab) if a.export_dir else \
            export_rds(a, f, os.path.join(a.output, "_export_from_rds", safe_name(lab)))
        c_, g_, cl_, ng_, md_, cm_, na_ = load_export(od)
        md_ = md_.loc[cl_].copy()
        for c in (X_COL, Y_COL, SECTION_COL):
            if c not in md_.columns:
                sys.exit(f"{lab}: metadata column missing: {c} | available: {', '.join(md_.columns)}")
        found = sorted(md_[SECTION_COL].astype(str).unique())
        msg(f"  {lab}: {len(found)} sections: " + ", ".join(
            f"{s} ({n})" for s, n in md_[SECTION_COL].astype(str).value_counts().sort_index().items()))
        for s_, n_ in md_[SECTION_COL].astype(str).value_counts().sort_index().items():
            sec_log.append(dict(object=lab, input=f, section=s_, n_cells=int(n_)))
        if lab in EXPECTED_N_SAMPLES and len(found) != EXPECTED_N_SAMPLES[lab]:
            msg(f"  NOTE: {lab} has {len(found)} sections; {EXPECTED_N_SAMPLES[lab]} samples expected (check if one sample spans several sections)")
        msg(f"  {lab}: {fmt_n(len(cl_))} cells x {fmt_n(len(g_))} probes | neg assay: {na_}")
        parts.append(dict(lab=lab, counts=c_, genes=np.asarray(g_), cells=np.asarray(cl_),
                          neg=ng_.loc[cl_].values.astype(float), md=md_, cm=cm_, neg_assay=na_))
    pd.DataFrame(sec_log).to_csv(os.path.join(a.output, "sections_per_object.csv"), index=False)
    if a.check_only:
        msg("SECTIONS PER OBJECT (also in sections_per_object.csv):\n" + pd.DataFrame(sec_log).to_string(index=False))
        msg("--check-only: stopping here. If the objects and sections above are right, run again without --check-only.")
        return
    # genes: the same CosMx panel is expected; keep the probes present in every object (order of the first)
    common = set(parts[0]["genes"])
    for p_ in parts[1:]:
        common &= set(p_["genes"])
    panel_all = np.array([g for g in parts[0]["genes"] if g in common])
    for p_ in parts:
        if len(p_["genes"]) != len(panel_all):
            msg(f"NOTE: {p_['lab']} has {len(p_['genes'])} probes; the {len(panel_all)} shared by all objects are used")
        gi = pd.Index(p_["genes"]).get_indexer(panel_all)
        p_["counts"] = p_["counts"][:, gi]
    # combined objects: prefix cell ids and section names with the dataset label (they can repeat between objects)
    x_offset = 0.0
    for p_ in parts:
        md_ = p_["md"]
        md_["condition"] = p_["lab"]
        md_["x_orig"] = md_[X_COL].astype(float)
        md_["y_orig"] = md_[Y_COL].astype(float)
        if multi:
            p_["cells"] = np.array([f"{p_['lab']}_{c}" for c in p_["cells"]])
            md_.index = p_["cells"]
            md_[SECTION_COL] = p_["lab"] + "_" + md_[SECTION_COL].astype(str)
            # datasets drawn side by side in the tissue plots only (x_orig / y_orig keep the real coordinates)
            xmin, xmax = md_[X_COL].min(), md_[X_COL].max()
            md_[X_COL] = md_[X_COL].astype(float) - xmin + x_offset
            x_offset += (xmax - xmin) + 2.0
    counts = sp.vstack([p_["counts"] for p_ in parts]).tocsr()
    cells = np.concatenate([p_["cells"] for p_ in parts])
    if len(set(cells)) != len(cells):
        sys.exit("duplicated cell ids")
    neg = pd.Series(np.concatenate([p_["neg"] for p_ in parts]), index=cells)
    shared_cols = [c for c in parts[0]["md"].columns if all(c in p_["md"].columns for p_ in parts)]
    md = pd.concat([p_["md"][shared_cols] for p_ in parts])
    md.index = cells
    cm = parts[0]["cm"]
    neg_assay = ", ".join(sorted({p_["neg_assay"] for p_ in parts}))
    del parts
    if multi:
        msg("combined object: " + ", ".join(f"{lab} {fmt_n((md['condition'] == lab).sum())}" for lab, _ in datasets)
            + f" = {fmt_n(len(cells))} cells (column 'condition')")
    import re
    ctrl = np.array([bool(re.match(CTRL_REGEX, g)) for g in panel_all])
    counts = counts[:, ~ctrl]
    panel_genes = panel_all[~ctrl]
    negmean = neg.loc[cells].values.astype(float)
    tot = np.asarray(counts.sum(1)).ravel()
    keep = tot > 0
    counts, negmean, cells = counts[keep], negmean[keep], cells[keep]
    md = md.loc[cells]
    if not np.allclose(counts.data, np.round(counts.data)):
        sys.exit("counts are not integers: give RAW counts")
    counts = counts.astype(np.float64).tocsr()
    counts.sort_indices()
    xy = md[[X_COL, Y_COL]].values.astype(float)
    section = md[SECTION_COL].astype(str).values
    condition = md["condition"].astype(str).values
    xy_orig = md[["x_orig", "y_orig"]].values.astype(float)
    conds = [lab for lab, _ in datasets]
    tot = np.asarray(counts.sum(1)).ravel()
    msg(f"{fmt_n(len(cells))} cells x {fmt_n(len(panel_genes))} genes | control probes removed: {ctrl.sum()} | "
        f"0-count cells removed: {(~keep).sum()} | neg assay: {neg_assay}")
    msg("transcripts per cell:", pd.Series(tot).describe().round(1).to_dict())

    # 17 cell types -> probes on the panel (CosMx combined probes "IGHG1/2" carry IGHG1 and IGHG2)
    sym2probe = {}
    for p in panel_genes:
        parts = p.split("/")
        syms = [parts[0]] + ([re.sub(r"[0-9]+$", "", parts[0]) + q for q in parts[1:]] if len(parts) > 1 else [])
        for s in syms:
            sym2probe.setdefault(s, p)
    canon, canon_n = {}, {}
    canon_rows = []
    for ct, grp in cm.groupby("cell_type", sort=False):
        gl = list(dict.fromkeys(str(g).strip() for g in grp.gene))
        pr, miss = [], []
        for g in gl:
            s = g if (g in sym2probe or g not in GENE_ALIASES) else GENE_ALIASES[g]
            (pr.append(sym2probe[s]) if s in sym2probe else miss.append(g))
        pr = list(dict.fromkeys(pr))
        canon[ct], canon_n[ct] = pr, len(gl)
        canon_rows.append(dict(cell_type=ct, n_markers=len(gl), n_on_panel=len(pr), on_panel=", ".join(pr),
                               not_on_panel=", ".join(miss)))
    canon_tab = pd.DataFrame(canon_rows)
    print(canon_tab[["cell_type", "n_markers", "n_on_panel"]].to_string(index=False))

    # ALL genes are used for clustering
    genes_cluster = panel_genes
    gene_mean = np.asarray(counts.mean(0)).ravel()
    bg_level = negmean.mean()
    canon_all = set(g for v in canon.values() for g in v)
    pd.DataFrame(dict(gene=panel_genes, mean_counts_per_cell=np.round(gene_mean, 4),
                      x_background=np.round(gene_mean / bg_level, 2),
                      canonical_marker=[g in canon_all for g in panel_genes], used_for_clustering=True)) \
        .sort_values("mean_counts_per_cell", ascending=False) \
        .to_csv(os.path.join(a.output, "genes_used_for_clustering.csv"), index=False)
    msg(f"genes used for clustering: ALL {fmt_n(len(genes_cluster))} panel genes (background = {bg_level:.3g} counts/probe/cell)")

    # background per section (neg = slope x mean counts per gene; slope fitted within each section)
    s_cell = tot / counts.shape[1]

    def fit_bg(i):
        b = np.sum(negmean[i] * s_cell[i]) / np.sum(s_cell[i] ** 2)
        return b if np.isfinite(b) and b > 0 else np.nan
    slope_all = fit_bg(np.arange(len(cells)))
    secs, sec_n = np.unique(section, return_counts=True)
    msg(f"{len(secs)} sections: " + ", ".join(f"{s} ({fmt_n(n)} cells)" for s, n in zip(secs, sec_n)))
    if a.expected_sections and len(secs) != a.expected_sections:
        sys.exit(f"the object holds {len(secs)} sections, expected {a.expected_sections}. Fix section_id or use --expected-sections")
    slopes = pd.Series({s: fit_bg(np.where(section == s)[0]) for s in secs})
    if not np.isfinite(slope_all):
        slope_all = 1e-3
        msg("NOTE: no negative-probe counts at all - background set to 0.001 x mean counts per gene")
    if slopes.isna().any():
        msg("NOTE: no negative-probe counts in section(s) " + ", ".join(slopes.index[slopes.isna()]) +
            " - the slope shared by all sections is used there")
        slopes = slopes.fillna(slope_all)
    bg_cell = slopes.loc[section].values * s_cell
    bg_cell[bg_cell <= 0] = min(1e-5, bg_cell[bg_cell > 0].min())
    bg_tab = pd.DataFrame(dict(section=secs, slope=slopes.values, slope_vs_one_shared_slope=np.round(slopes.values / slope_all, 2),
                               cells=sec_n,
                               mean_neg_per_probe=[negmean[section == s].mean() for s in secs],
                               mean_bg_per_gene=[bg_cell[section == s].mean() for s in secs]))
    bg_tab.to_csv(os.path.join(a.output, "background_per_section.csv"), index=False)
    print(bg_tab.to_string(index=False))
    nc_ = int(np.ceil(np.sqrt(len(secs))))
    fig, axs = plt.subplots(int(np.ceil(len(secs) / nc_)), nc_, figsize=(12, 9), squeeze=False)
    rng = np.random.default_rng(SEED)
    for ax in axs.ravel():
        ax.axis("off")
    for i, s in enumerate(secs):
        ax = axs.ravel()[i]
        ax.axis("on")
        idx = np.where(section == s)[0]
        idx = rng.choice(idx, min(len(idx), 5000), replace=False)
        ax.scatter(s_cell[idx], negmean[idx], s=1, alpha=0.3, c="black", linewidths=0)
        xs = np.array([0, s_cell[idx].max()])
        ax.plot(xs, slopes[s] * xs, c="red", lw=1.2)
        ax.plot(xs, slope_all * xs, c="grey", ls="--")
        ax.set_title(s, fontweight="bold", fontsize=9)
    fig.suptitle(f"{run_label}: background per section (red = own slope, used; dashed = one shared slope, not used)",
                 fontweight="bold", fontsize=10)
    fig.supxlabel("mean counts per gene in the cell")
    fig.supylabel("mean negative-probe count in the cell")
    savefig(fig, os.path.join(a.output, "background_fit_per_section.png"))

    # cohorts
    cohort, cohort_cols = None, []
    if USE_COHORTS and not a.no_cohorts:
        cc = [c for c in md.columns if c.startswith("Mean.")]
        area = [c for c in ("Area.um2", "Area") if c in md.columns]
        cc += area[:1]
        cc = [c for c in cc if pd.api.types.is_numeric_dtype(md[c]) and not md[c].isna().any() and md[c].std() > 0]
        if cc:
            cmat = md[cc].values.astype(float)
            if COHORT_WITHIN_SECTION:
                for s in secs:
                    i = np.where(section == s)[0]
                    for j in range(cmat.shape[1]):
                        cmat[i, j] = norm.ppf(rankdata(cmat[i, j]) / (len(i) + 1))
            cohort = fast_cohorting(cmat, gaussian_transform=not COHORT_WITHIN_SECTION, seed=SEED)
            cohort_cols = cc
            pd.DataFrame(dict(cell_id=cells, section=section, cohort=cohort)).to_csv(os.path.join(a.output, "cohorts.csv"), index=False)
            msg(f"cohorts: {len(np.unique(cohort))} from {', '.join(cc)} (cohorts.csv)")
        else:
            msg("no usable immunofluorescence / area columns in the metadata - running WITHOUT cohorts")

    # ------------------------------------------------------------- CHUNK 3: number of clusters from evidence
    ev_dir = mkdir(a.output, "00_choose_n_evidence")
    mkdir(ev_dir, "fits")

    def n_distinct_genes(P):
        out = []
        for k in range(P.shape[1]):
            other = np.delete(P, k, axis=1).max(1) if P.shape[1] > 1 else np.zeros(P.shape[0])
            out.append(int(np.sum((P[:, k] >= DISTINCT_MIN_LEVEL) & (P[:, k] >= DISTINCT_FOLD * other))))
        return np.array(out)

    if a.n_override is None:
        if a.train_cells + a.test_cells > len(cells):
            # fewer cells than train + test: keep the 2:1 train:test ratio and use all cells
            a.test_cells = len(cells) // 3
            a.train_cells = len(cells) - a.test_cells
            msg(f"only {fmt_n(len(cells))} cells: using {fmt_n(a.train_cells)} train + {fmt_n(a.test_cells)} test cells")
        ok_n = [n for n in n_candidates if n <= a.train_cells // 25]
        if len(ok_n) < len(n_candidates):
            dropped = [n for n in n_candidates if n not in ok_n]
            if not ok_n:
                ok_n = [min(n_candidates)]
                dropped = [n for n in n_candidates if n != ok_n[0]]
            msg(f"NOTE: only {fmt_n(a.train_cells)} train cells - candidates {dropped} dropped (< 25 cells per cluster)")
            n_candidates = ok_n
        rng = np.random.default_rng(SEED)
        perm = rng.permutation(len(cells))
        test_i = perm[:a.test_cells]
        train_i = perm[a.test_cells:a.test_cells + a.train_cells]
        pd.DataFrame(dict(cell_id=np.concatenate([cells[train_i], cells[test_i]]),
                          set=["train"] * len(train_i) + ["test"] * len(test_i),
                          section=np.concatenate([section[train_i], section[test_i]]))) \
            .to_csv(os.path.join(ev_dir, "train_test_cells.csv"), index=False)
        X_test, bg_test = counts[test_i], bg_cell[test_i]
        fit_key = key_hash(dict(train=cells[train_i].tolist(), test=cells[test_i].tolist(), genes=list(genes_cluster),
                                bg=np.round(slopes.values, 8).tolist(),
                                cohort=None if cohort is None else cohort[train_i].tolist(), ist=IST))
        fits = {}
        for n in n_candidates:
            for sd_ in EVID_SEEDS:
                f = os.path.join(ev_dir, "fits", f"fit_n{n:02d}_seed{sd_}.pkl")
                fx = load_pkl(f)
                if fx is None or fx.get("key") != fit_key:
                    msg(f"evidence fit: n = {n}, seed {sd_}  ({fmt_n(len(train_i))} train cells)")
                    r = insitutype_unsup(counts[train_i], bg_cell[train_i], n,
                                         None if cohort is None else cohort[train_i], seed=sd_, n_jobs=nj)
                    P = r["profiles"]
                    props = np.array([np.sum(r["clust"] == k) for k in r["lv"]], float)
                    props = np.maximum(props, 1) / np.maximum(props, 1).sum()
                    ll = nb_loglik(X_test, P, bg_test, IST["size"], nj)
                    lp = ll + np.log(props)
                    fx = dict(key=fit_key, n=n, seed=sd_, profiles=P, props=props,
                              test_mix_ll=logsumexp(lp, axis=1), test_clust=np.array(r["lv"])[lp.argmax(1)],
                              n_nonempty=len(r["lv"]))
                    save_pkl(fx, f)
                fits[(n, sd_)] = fx
        rows, mlls = [], []
        sec_t = section[test_i]
        for n in n_candidates:
            fs = [fits[(n, s)] for s in EVID_SEEDS]
            mll = np.mean([z["test_mix_ll"] for z in fs], axis=0)
            best = fs[int(np.argmax([z["test_mix_ll"].mean() for z in fs]))]
            nd = n_distinct_genes(best["profiles"])
            tc = best["test_clust"]
            dom = pd.crosstab(tc, sec_t)
            dom = (dom.max(axis=1) / dom.sum(axis=1)).values
            vc = pd.Series(tc).value_counts()
            domc = pd.crosstab(tc, condition[test_i])
            domc = (domc.max(axis=1) / domc.sum(axis=1)).values
            rows.append(dict(n=n, heldout_ll_per_cell=mll.mean(),
                             ARI_between_seeds=ari(fs[0]["test_clust"], fs[1]["test_clust"]) if len(fs) > 1 else np.nan,
                             min_distinct_genes=int(nd.min()), n_clusters_lt_min_distinct=int(np.sum(nd < EVID_MIN_DISTINCT)),
                             clusters_used_test=len(vc), smallest_cluster_pct_test=round(100 * vc.min() / len(tc), 2),
                             n_clusters_gt80pct_one_section=int(np.sum(dom > 0.8)),
                             n_clusters_gt90pct_one_condition=int(np.sum(domc > 0.9)) if multi else 0))
            mlls.append(mll)
        ev = pd.DataFrame(rows)
        ev["gain_vs_prev"] = np.concatenate([[np.nan], np.diff(ev.heldout_ll_per_cell.values)])
        z = [np.nan]
        for i in range(1, len(ev)):
            d = mlls[i] - mlls[i - 1]
            z.append(d.mean() / (d.std(ddof=1) / np.sqrt(len(d))))
        ev["z_vs_prev"] = z
        ev["pass_gain"] = ev.z_vs_prev.isna() | (ev.z_vs_prev >= EVID_MIN_Z)
        ev["pass_ARI"] = ev.ARI_between_seeds.isna() | (ev.ARI_between_seeds >= EVID_MIN_ARI)
        ev["pass_distinct"] = ev.n_clusters_lt_min_distinct == 0
        ev["pass_all"] = ev.pass_gain & ev.pass_ARI & ev.pass_distinct
        fails = np.where(~ev.pass_all.values)[0]
        first_fail = fails[0] if len(fails) else None
        n_chosen = int(ev.n.max() if first_fail is None else ev.n.iloc[0] if first_fail == 0 else ev.n.iloc[first_fail - 1])
        ev.round(4).to_csv(os.path.join(ev_dir, "evidence_per_n.csv"), index=False)
        print(ev.round(4).to_string(index=False))
        panels = [("held-out log-lik per test cell", "heldout_ll_per_cell", None),
                  ("gain z vs previous n", "z_vs_prev", EVID_MIN_Z), ("ARI between seeds", "ARI_between_seeds", EVID_MIN_ARI),
                  ("min distinct genes per cluster", "min_distinct_genes", EVID_MIN_DISTINCT)]
        fig, axs = plt.subplots(4, 1, figsize=(7, 11), sharex=True)
        for ax, (t, c, thr) in zip(axs, panels):
            d = ev[["n", c]].dropna()
            ax.plot(d.n, d[c], "-o", c="black")
            if thr is not None:
                ax.axhline(thr, ls="--", c="grey")
            ax.axvline(n_chosen, ls="--", c="red")
            ax.set_title(t, fontweight="bold", fontsize=10)
            ax.grid(alpha=0.3)
        axs[-1].set_xticks(n_candidates)
        axs[-1].set_xlabel("number of clusters")
        fig.suptitle(f"{run_label}: number of clusters from evidence\nred = chosen n = {n_chosen}; dashed grey = pass thresholds",
                     fontweight="bold", fontsize=10)
        fig.tight_layout()
        savefig(fig, os.path.join(ev_dir, "evidence_plot.png"))
        if first_fail is None:
            why = "every candidate passed - the best n may be ABOVE the largest candidate: add larger --n-candidates"
        else:
            fr = ev.iloc[first_fail]
            parts = []
            if not fr.pass_gain:
                parts.append(f"held-out gain z = {fr.z_vs_prev:.2f} < {EVID_MIN_Z}")
            if not fr.pass_ARI:
                parts.append(f"ARI = {fr.ARI_between_seeds:.2f} < {EVID_MIN_ARI}")
            if not fr.pass_distinct:
                parts.append(f"{fr.n_clusters_lt_min_distinct} cluster(s) with < {EVID_MIN_DISTINCT} distinct genes")
            why = f"n = {fr.n} failed: " + "; ".join(parts)
        rep = [f"chosen n = {n_chosen}",
               f"candidates: {', '.join(map(str, n_candidates))} | train cells {len(train_i)} | test cells {len(test_i)} | seeds {EVID_SEEDS}",
               f"rule: going up, last n with held-out gain z >= {EVID_MIN_Z}, ARI >= {EVID_MIN_ARI}, every cluster >= {EVID_MIN_DISTINCT} distinct genes",
               f"stopped because: {why}"]
        if first_fail == 0:
            rep.append("WARNING: even the smallest candidate failed - the data support very few clusters; consider smaller --n-candidates.")
        rep += ["", "columns of evidence_per_n.csv:",
                "  heldout_ll_per_cell  mean log-likelihood of TEST cells under the fitted mixture (higher = better)",
                "  gain_vs_prev / z_vs_prev  improvement over the previous candidate, and its paired z over test cells",
                "  ARI_between_seeds  agreement of the two seeds' assignments of the test cells (1 = identical)",
                "  min_distinct_genes  fewest genes any cluster has at >= 2 x every other cluster (profile >= 0.05)",
                "  n_clusters_gt80pct_one_section  clusters whose test cells come >80% from one section (check x-y maps)",
                "  n_clusters_gt90pct_one_condition  (combined objects) clusters whose test cells come >90% from one condition"]
        open(os.path.join(ev_dir, "chosen_n_report.txt"), "w").write("\n".join(rep) + "\n")
        msg("\n".join(rep[:4]))
        del X_test, fits
    else:
        n_chosen = a.n_override
        open(os.path.join(ev_dir, "chosen_n_report.txt"), "w").write(f"chosen n = {n_chosen}\nrule = --n-override\n")
    msg("number of clusters used:", n_chosen)

    # ------------------------------------------------------------- CHUNK 4
    # log-normalised data (Seurat LogNormalize, scale factor 1e4)
    D = sp.diags(1e4 / tot) @ counts
    D.data = np.log1p(D.data)
    D = D.tocsr()
    n_feat_total = len(panel_genes)

    um_file = os.path.join(a.output, f"00_expression_UMAP_coords_PC{UMAP_SET['n_pcs']}_NN{UMAP_SET['n_neighbors']}.csv")
    um = None
    if os.path.exists(um_file):
        t = pd.read_csv(um_file)
        if t.cell_id.astype(str).tolist() == cells.tolist():
            um = t[["UMAP_1", "UMAP_2"]].values
    if um is None:
        msg("expression UMAP (variable genes -> PCA -> UMAP) ...")
        um = expression_umap(counts, D, UMAP_SET["n_variable_features"], UMAP_SET["n_pcs"], UMAP_SET["n_neighbors"], SEED)
        pd.DataFrame(dict(cell_id=cells, UMAP_1=um[:, 0], UMAP_2=um[:, 1])).to_csv(um_file, index=False)

    RESUME["umap_ref"] = os.path.getmtime(um_file)
    # gene x cluster summaries need cluster indicator products; precompute expm1 / binary copies once
    E = D.copy()
    E.data = np.expm1(E.data)
    Bn = D.copy()
    Bn.data = np.ones_like(Bn.data)

    for n_k in list(dict.fromkeys([n_chosen] + extra_n)):
        out = mkdir(a.output, f"N{n_k}")
        tag = f"{run_label} | unsupervised InSituType (Python) | N{n_k}"
        msg(f"\n########## {tag} ##########")

        # 4a. clustering of all cells (cached)
        f_res = os.path.join(out, "insitutype_unsup_results.pkl")
        rkey = key_hash(dict(n=n_k, cells=cells.tolist(), genes=list(genes_cluster), bg=np.round(slopes.values, 8).tolist(),
                             cohort=None if cohort is None else cohort.tolist(), ist=IST))
        saved = load_pkl(f_res)
        if saved is not None and saved.get("key") == rkey:
            res = saved["res"]
        else:
            res = insitutype_unsup(counts, bg_cell, n_k, cohort, seed=SEED, n_jobs=nj)
            save_pkl(dict(key=rkey, res=res, input=a.input), f_res)
        RESUME["ref"] = os.path.getmtime(f_res)
        f_ll_chk = os.path.join(out, f"UMAP_InSituType_logliks_coords_NN{LL_UMAP_NEIGHBORS}.csv")
        f_par = os.path.join(out, "parameters.csv")
        if have(f_par) and os.path.exists(f_ll_chk) and \
                os.path.getmtime(f_par) >= max(RESUME["umap_ref"], os.path.getmtime(f_ll_chk)) - 1:
            msg(f"N{n_k}: every output is already there (parameters.csv newer than the clustering result) - skipped")
            continue
        clust, lv = res["clust"], res["lv"]
        prob = res["prob"]
        cols = dict(zip(lv, pal(len(lv))))
        codes = np.searchsorted(lv, clust)
        K = len(lv)
        cnt = pd.Series(clust).value_counts().reindex(lv).fillna(0).astype(int)
        key = pd.DataFrame(dict(cluster=lv, n_cells=cnt.values))
        key["pct_cells"] = np.round(100 * key.n_cells / key.n_cells.sum(), 2)
        key["mean_posterior"] = np.round(pd.Series(prob).groupby(clust).mean().reindex(lv).values, 3)
        key["median_transcripts"] = pd.Series(tot).groupby(clust).median().reindex(lv).values
        st = pd.crosstab(pd.Categorical(clust, lv), section)
        sec_share = st.sum(axis=0) / st.values.sum()
        key["top_section"] = st.idxmax(axis=1).values
        key["pct_from_top_section"] = np.round(100 * st.max(axis=1).values / st.sum(axis=1).values, 1)
        key["top_section_pct_of_all_cells"] = np.round(100 * sec_share.loc[key.top_section].values, 1)
        key["n_sections_with_5pct"] = (st.div(st.sum(axis=1), axis=0) >= 0.05).sum(axis=1).values
        ctab = pd.crosstab(pd.Categorical(clust, lv), pd.Categorical(condition, conds))
        cond_share = ctab.sum(axis=0) / ctab.values.sum()
        for cnd in conds:
            key[f"pct_{cnd}"] = np.round(100 * ctab[cnd].values / ctab.sum(axis=1).values, 1)
        if multi:
            for cnd in conds:
                key[f"enrich_{cnd}"] = np.round((ctab[cnd].values / ctab.sum(axis=1).values) / max(cond_share[cnd], 1e-12), 2)
        print(key.to_string(index=False))
        if K < n_k:
            msg(f"NOTE: only {K} of {n_k} clusters received cells")
        ratio = key.n_cells.max() / key.n_cells.min()
        if K >= 6 and ratio < 1.5:
            msg(f"WARNING: cluster sizes are almost equal (largest / smallest = {ratio:.2f}): this usually means the clustering "
                "overfitted noise. Consider fewer clusters (--n-override), delete insitutype_unsup_results.pkl and re-run.")
        pd.DataFrame(dict(cluster=lv, colour=[cols[k] for k in lv])).to_csv(os.path.join(out, "cluster_colours_used.csv"), index=False)
        ccol = np.array([cols[c] for c in clust])

        # 4b. flightpath
        fp_dir = mkdir(out, "01_flightpath")
        cellpos, clustpos, conf = flightpath_layout(res["probs"], res["profiles"], SEED)
        pd.DataFrame(dict(cell_id=cells, x=cellpos[:, 0], y=cellpos[:, 1], cluster=clust, confidence=np.round(conf, 4))) \
            .to_csv(os.path.join(fp_dir, "flightpath_cell_coords.csv"), index=False)   # the layout of flightpath_clusters.png
        fig, ax = plt.subplots(figsize=(9, 9))
        scatter_ax(ax, cellpos[:, 0], cellpos[:, 1], ccol, s=0.4)
        for k, (cx, cy) in zip(lv, clustpos):
            ax.text(cx, cy, k, fontweight="bold", fontsize=11, ha="center", va="center")
        ax.legend(handles=legend_handles(lv, cols, cnt), loc="lower right", fontsize=6, frameon=True)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(tag, fontsize=9, fontweight="bold")
        savefig(fig, os.path.join(fp_dir, "flightpath_clusters.png"))
        key["mean_confidence_flightpath"] = np.round(pd.Series(conf).groupby(clust).mean().reindex(lv).values, 3)

        # 4c. tissue x-y
        xy_dir = mkdir(out, "02_xy")
        mkdir(xy_dir, "per_cluster")
        mkdir(xy_dir, "per_section")
        w, h = np.ptp(xy[:, 0]), np.ptp(xy[:, 1])
        sc = 14 / max(w, h, 1e-9)
        o = np.random.default_rng(1).permutation(len(cells))
        fig, ax = plt.subplots(figsize=(max(5, w * sc), max(5, h * sc)))
        scatter_ax(ax, xy[o, 0], xy[o, 1], ccol[o], s=0.3)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(tag, fontsize=8, fontweight="bold")
        ax.legend(handles=legend_handles(lv, cols, cnt), loc="upper right", fontsize=7)
        savefig(fig, os.path.join(xy_dir, "xy_all_clusters.png"))
        for k in lv:
            m = clust == k
            fig, ax = plt.subplots(figsize=(max(5, w * sc), max(5, h * sc)))
            scatter_ax(ax, xy[:, 0], xy[:, 1], ccol, s=0.3, alpha=0.3)
            scatter_ax(ax, xy[m, 0], xy[m, 1], "black", s=0.3)
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"{k} (n = {fmt_n(m.sum())})", fontweight="bold")
            savefig(fig, os.path.join(xy_dir, "per_cluster", f"xy_{k}.png"))
        for s in secs:
            i = np.where(section == s)[0]
            i = i[np.random.default_rng(1).permutation(len(i))]
            ws, hs = np.ptp(xy[i, 0]), np.ptp(xy[i, 1])
            ss = 10 / max(ws, hs, 1e-9)
            fig, ax = plt.subplots(figsize=(max(4, ws * ss) + 2.5, max(4, hs * ss)))
            scatter_ax(ax, xy[i, 0], xy[i, 1], ccol[i], s=1.5)
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"{tag}\n{s} (n = {fmt_n(len(i))})", fontsize=8, fontweight="bold")
            nn = pd.Series(clust[i]).value_counts()
            ax.legend(handles=legend_handles([k for k in lv if k in nn.index], cols, nn), loc="upper left",
                      bbox_to_anchor=(1.0, 1.0), frameon=False)
            savefig(fig, os.path.join(xy_dir, "per_section", safe_name(s) + ".png"))

        # 4d. expression UMAP
        um_dir = mkdir(out, "03_UMAP")
        mkdir(um_dir, "per_cluster")
        fig, ax = plt.subplots(figsize=(9, 9))
        scatter_ax(ax, um[:, 0], um[:, 1], ccol, s=0.2)
        for k in lv:
            m = clust == k
            ax.text(np.median(um[m, 0]), np.median(um[m, 1]), k, fontweight="bold", fontsize=11)
        ax.legend(handles=legend_handles(lv, cols, cnt), loc="lower right", fontsize=6)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(tag, fontsize=9, fontweight="bold")
        savefig(fig, os.path.join(um_dir, "UMAP_all_clusters.png"))
        if multi:
            ccols = dict(zip(conds, ["#1F77B4", "#D62728", "#2CA02C", "#9467BD", "#FF7F0E"][:len(conds)]))
            o2 = np.random.default_rng(SEED).permutation(len(cells))
            fig, ax = plt.subplots(figsize=(9, 9))
            scatter_ax(ax, um[o2, 0], um[o2, 1], [ccols[c] for c in condition[o2]], s=0.2)
            cn = pd.Series(condition).value_counts()
            ax.legend(handles=legend_handles(conds, ccols, cn), loc="lower right", fontsize=8)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"{tag}\nexpression UMAP coloured by condition", fontsize=9, fontweight="bold")
            savefig(fig, os.path.join(um_dir, "UMAP_by_condition.png"))
            fig, axs = plt.subplots(1, len(conds), figsize=(6 * len(conds), 6), squeeze=False)
            for ax, cnd in zip(axs[0], conds):
                m = condition == cnd
                scatter_ax(ax, um[~m, 0], um[~m, 1], "#E0E0E0", s=0.1)
                scatter_ax(ax, um[m, 0], um[m, 1], ccol[m], s=0.2)
                ax.axis("off")
                ax.set_title(f"{cnd} (n = {fmt_n(m.sum())})", fontweight="bold")
            fig.suptitle(f"{tag}\nclusters within each condition", fontsize=9, fontweight="bold")
            savefig(fig, os.path.join(um_dir, "UMAP_clusters_split_by_condition.png"))
        for k in lv:
            m = clust == k
            fig, ax = plt.subplots(figsize=(8, 8))
            scatter_ax(ax, um[:, 0], um[:, 1], ccol, s=0.2, alpha=0.3)
            scatter_ax(ax, um[m, 0], um[m, 1], "black", s=0.2)
            ax.axis("off")
            ax.set_title(f"{k} (n = {fmt_n(m.sum())})", fontweight="bold")
            savefig(fig, os.path.join(um_dir, "per_cluster", f"UMAP_{k}.png"))

        # 4e. cluster profiles (genes scaled to their max, floor 0.2)
        hm0 = mkdir(out, "04_profiles_heatmaps")
        P = res["profiles"]
        pd.DataFrame(P, index=genes_cluster, columns=lv).rename_axis("gene").reset_index() \
            .to_csv(os.path.join(hm0, "cluster_profiles.csv"), index=False)
        kg = P.max(1) > 0.2
        M = (P / np.maximum(P.max(1, keepdims=True), 0.2))[kg]
        wcm = LinearSegmentedColormap.from_list("wb", ["white", "darkblue"])
        if M.shape[0] > 1:
            plain_heatmap(M, genes_cluster[kg], lv, tag, os.path.join(hm0, "cluster_profiles_heatmap.png"), wcm, False)
            plain_heatmap(M, genes_cluster[kg], lv, tag, os.path.join(hm0, "cluster_profiles_heatmap_gene_names.pdf"), wcm,
                          True, h=max(20, 0.06 * M.shape[0]), w=10)

        # 4f. tables
        pd.DataFrame(dict(cell_id=cells, condition=condition, section=section, x=xy_orig[:, 0], y=xy_orig[:, 1],
                          x_plot=xy[:, 0], y_plot=xy[:, 1], UMAP_1=um[:, 0], UMAP_2=um[:, 1],
                          cluster=clust, posterior_prob=np.round(prob, 4))).to_csv(os.path.join(out, "cells_cluster.csv"), index=False)
        pd.crosstab(pd.Series(section, name="section"), pd.Categorical(clust, lv)).reset_index() \
            .to_csv(os.path.join(out, "cluster_counts_per_section.csv"), index=False)
        canon_tab.to_csv(os.path.join(out, "canonical_markers_on_panel.csv"), index=False)
        cct = pd.DataFrame({"cluster": lv})
        for cnd in conds:
            cct[f"n_{cnd}"] = ctab[cnd].values
        for cnd in conds:
            cct[f"pct_of_cluster_{cnd}"] = np.round(100 * ctab[cnd].values / ctab.sum(axis=1).values, 2)
        for cnd in conds:
            cct[f"pct_of_all_{cnd}_cells"] = np.round(100 * ctab[cnd].values / max(ctab[cnd].sum(), 1), 2)
        cct.to_csv(os.path.join(out, "cluster_counts_per_condition.csv"), index=False)

        # 4g. markers
        fam_dir = mkdir(out, "05_findallmarkers")
        ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(K, len(codes)))
        nk = np.bincount(codes, minlength=K).astype(float)
        PCT = pd.DataFrame((np.asarray((ind @ Bn).todense()) / nk[:, None]).T, index=panel_genes, columns=lv)
        AVG = pd.DataFrame((np.asarray((ind @ D).todense()) / nk[:, None]).T, index=panel_genes, columns=lv)
        AVGE = pd.DataFrame((np.asarray((ind @ E).todense()) / nk[:, None]).T, index=panel_genes, columns=lv)
        PCT.round(4).rename_axis("gene").reset_index().to_csv(os.path.join(fam_dir, "pct_expressing_gene_x_cluster.csv"), index=False)
        AVG.round(4).rename_axis("gene").reset_index().to_csv(os.path.join(fam_dir, "mean_logexpr_gene_x_cluster.csv"), index=False)
        bgg = PCT.index[PCT.min(axis=1) >= 0.25]
        pd.DataFrame(dict(gene=bgg, min_pct=PCT.loc[bgg].min(axis=1).round(3).values, max_pct=PCT.loc[bgg].max(axis=1).round(3).values)) \
            .to_csv(os.path.join(fam_dir, "genes_high_in_every_cluster_background_or_housekeeping.csv"), index=False)

        clust_hash = key_hash(clust.tolist())
        f_fam = os.path.join(fam_dir, "FindAllMarkers_all_results.pkl")
        fam = load_pkl(f_fam)
        if fam is None or fam.get("clust") != clust_hash:
            mk = find_all_markers(D, codes, lv, panel_genes, FAM_LOGFC, FAM_MIN_PCT, n_feat_total)
            save_pkl(dict(markers=mk, clust=clust_hash), f_fam)
        else:
            mk = fam["markers"]
        mk = mk.copy()
        mk["pct_ratio"] = np.round(mk["pct.1"] / np.maximum(mk["pct.2"], 1e-3), 2)
        sig = mk[(mk.p_val_adj < PADJ_MAX) & (mk.avg_log2FC >= FAM_LOGFC)].copy()
        sig = sig.sort_values(["cluster", "avg_log2FC"], ascending=[True, False])
        sig["rank_logFC"] = sig.groupby("cluster").cumcount() + 1
        mk.to_csv(os.path.join(fam_dir, "FindAllMarkers_all_results.csv"), index=False)
        sig.to_csv(os.path.join(fam_dir, "FindAllMarkers_significant.csv"), index=False)

        f_pw = os.path.join(fam_dir, "pairwise_cluster_vs_cluster.pkl")
        pw = load_pkl(f_pw)
        if pw is None or pw.get("clust") != clust_hash:
            rngp = np.random.default_rng(SEED)
            gpos = {g: i for i, g in enumerate(panel_genes)}
            tabs = []
            for k in lv:
                gk = sig.gene[sig.cluster == k].values
                if not len(gk):
                    continue
                gidx = np.array([gpos[g] for g in gk])
                for j in lv:
                    if j == k:
                        continue
                    r = find_markers_pair(D, clust == k, clust == j, gidx, rngp, PAIRWISE_MAX_CELLS, n_feat_total)
                    r.insert(0, "gene", gk)
                    r.insert(0, "versus", j)
                    r.insert(0, "cluster", k)
                    tabs.append(r)
                msg(f"  pairwise done: cluster {k} ({len(gk)} genes x {K - 1} clusters)")
            pwt = pd.concat(tabs, ignore_index=True) if tabs else pd.DataFrame(
                columns=["cluster", "versus", "gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"])
            save_pkl(dict(tab=pwt, clust=clust_hash), f_pw)
        else:
            pwt = pw["tab"]
        pwt = pwt.copy()
        pwt.to_csv(os.path.join(fam_dir, "pairwise_cluster_vs_cluster_long.csv"), index=False)
        pwt["beats"] = (pwt.p_val_adj < PADJ_MAX) & (pwt.avg_log2FC >= UNIQUE_MIN_LOGFC)
        if len(pwt):
            spec = pwt.groupby(["cluster", "gene"], sort=False).apply(lambda d: pd.Series(dict(
                n_clusters_beaten=int(d.beats.sum()), n_other_clusters=K - 1,
                min_log2FC_vs_any_cluster=round(d.avg_log2FC.min(), 3), max_padj_vs_any_cluster=d.p_val_adj.max(),
                not_beaten=",".join(d.versus[~d.beats])))).reset_index()
        else:
            spec = pd.DataFrame(columns=["cluster", "gene", "n_clusters_beaten", "n_other_clusters",
                                         "min_log2FC_vs_any_cluster", "max_padj_vs_any_cluster", "not_beaten"])
        if len(spec):
            pv = PCT.values
            gi = PCT.index.get_indexer(spec.gene)
            ki = np.searchsorted(lv, spec.cluster)
            spec["pct_in_cluster"] = pv[gi, ki]
            oth = pv[gi].copy()
            oth[np.arange(len(gi)), ki] = -1
            spec["max_pct_other"] = oth.max(1)
            spec["cluster_with_max_pct_other"] = np.array(lv)[oth.argmax(1)]
            spec["score"] = np.round(np.maximum(spec.min_log2FC_vs_any_cluster.astype(float), 0) *
                                     (spec.pct_in_cluster - spec.max_pct_other), 4)
        spec = sig[["cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]] \
            .rename(columns={"avg_log2FC": "avg_log2FC_vs_rest", "p_val_adj": "p_val_adj_vs_rest"}) \
            .merge(spec, on=["cluster", "gene"], how="left")
        spec["n_clusters_beaten"] = spec.n_clusters_beaten.fillna(0).astype(int)
        for c in ("pct_in_cluster", "max_pct_other", "score"):
            if c not in spec:
                spec[c] = np.nan
        nb = spec.n_clusters_beaten
        spec["class"] = np.where((nb == K - 1) & (spec.pct_in_cluster >= FAM_MIN_PCT) &
                                 (spec.pct_in_cluster >= UNIQUE_MIN_RATIO * spec.max_pct_other), "unique",
                                 np.where(nb == K - 2, "shared_with_one_cluster",
                                          np.where(nb == K - 1, "up_vs_every_cluster_but_low_ratio", "shared")))
        spec = spec.sort_values(["cluster", "class", "score"], ascending=[True, True, False])
        spec.to_csv(os.path.join(fam_dir, "markers_with_specificity_all_significant.csv"), index=False)
        order = {k: i for i, k in enumerate(lv)}
        uq = spec[spec["class"] == "unique"].copy()
        uq = uq.assign(_o=uq.cluster.map(order)).sort_values(["_o", "score"], ascending=[True, False]).drop(columns="_o")
        uq["rank_unique"] = uq.groupby("cluster").cumcount() + 1
        uq.to_csv(os.path.join(fam_dir, "unique_genes_per_cluster.csv"), index=False)
        nu = spec[spec["class"] == "shared_with_one_cluster"].copy()
        nu = nu.assign(_o=nu.cluster.map(order)).sort_values(["_o", "score"], ascending=[True, False]).drop(columns="_o")
        nu.to_csv(os.path.join(fam_dir, "genes_shared_with_one_other_cluster.csv"), index=False)
        with pd.ExcelWriter(os.path.join(fam_dir, "unique_genes_per_cluster.xlsx")) as xw:
            for k in lv:
                uq[uq.cluster == k].to_excel(xw, sheet_name=f"cluster_{k}"[:31], index=False)
        n_uq = pd.DataFrame(dict(cluster=lv, n_significant_vs_rest=[int((sig.cluster == k).sum()) for k in lv],
                                 n_unique=[int((uq.cluster == k).sum()) for k in lv],
                                 n_shared_with_one=[int((nu.cluster == k).sum()) for k in lv]))
        print(n_uq.to_string(index=False))
        n_uq.to_csv(os.path.join(fam_dir, "n_genes_per_cluster.csv"), index=False)
        open(os.path.join(fam_dir, "README_how_to_read.txt"), "w").write("\n".join([
            "FindAllMarkers_all_results.csv : each cluster vs ALL other cells (Wilcoxon, only.pos, logfc >= 0.25, min.pct >= 0.05)",
            "FindAllMarkers_significant.csv : p_val_adj < 0.05 and avg_log2FC >= 0.25",
            "pairwise_cluster_vs_cluster_long.csv : each significant gene of cluster k tested vs EACH other cluster j",
            "markers_with_specificity_all_significant.csv : per gene x cluster, n_clusters_beaten, min log2FC vs any cluster,",
            "   pct_in_cluster, max_pct_other (and which cluster), score = min_log2FC x (pct_in_cluster - max_pct_other), class",
            "unique_genes_per_cluster.csv : class 'unique' = higher than in EVERY other cluster (padj < 0.05, log2FC >= 0.25 each)",
            f"   AND pct_in_cluster >= {FAM_MIN_PCT} AND pct_in_cluster >= {UNIQUE_MIN_RATIO} x max_pct_other; ranked by score",
            "genes_shared_with_one_other_cluster.csv : beats all but one cluster (column not_beaten = the cluster that shares it)",
            "genes_high_in_every_cluster_*.csv : detected in >= 25% of every cluster (background / housekeeping; never unique)",
            "pct_expressing / mean_logexpr gene x cluster : raw cluster summaries, no test"]) + "\n")

        # 4h. 17 cell types: score per cluster (suggestion only)
        hm_dir = mkdir(out, "06_heatmaps")
        av = AVG.values
        with np.errstate(invalid="ignore", divide="ignore"):
            Z = (av - av.mean(1, keepdims=True)) / av.std(1, ddof=1, keepdims=True)
        Z = pd.DataFrame(np.nan_to_num(Z), index=panel_genes, columns=lv)
        S = pd.DataFrame({ct: (Z.loc[pr].mean(axis=0) if pr else pd.Series(np.nan, index=lv)) for ct, pr in canon.items()}).T
        S.round(3).rename_axis("cell_type").reset_index().to_csv(os.path.join(hm_dir, "celltype_score_17celltypes_x_cluster.csv"), index=False)
        sug = []
        for k in lv:
            s_ = S[k].dropna().sort_values(ascending=False)
            sug.append(dict(cluster=k, top1=s_.index[0], score1=round(s_.iloc[0], 3),
                            top2=s_.index[1] if len(s_) > 1 else "", score2=round(s_.iloc[1], 3) if len(s_) > 1 else np.nan,
                            margin=round(s_.iloc[0] - s_.iloc[1], 3) if len(s_) > 1 else np.nan))
        sug = pd.DataFrame(sug)
        sug.to_csv(os.path.join(hm_dir, "suggested_celltype_per_cluster_CHECK_BEFORE_USE.csv"), index=False)
        print(sug.to_string(index=False))
        Sv = S.dropna()
        if len(Sv):
            plain_heatmap(Sv.values, Sv.index, lv, f"{tag}\n17 cell types: mean z-score of their canonical markers on the panel",
                          os.path.join(hm_dir, "celltype_score_17celltypes_heatmap.tiff"), BWR, True, cluster=False,
                          numbers=True, vmin=-1.5, vmax=1.5, w=2 + 0.45 * K + 2, h=7, fontsize_row=8)
        ramp = LinearSegmentedColormap.from_list("c", PAL28)      # = colorRampPalette(PAL28)(n cell types)
        ct_cols = {ct: matplotlib.colors.to_hex(ramp(i / max(len(canon) - 1, 1))) for i, ct in enumerate(canon)}
        def rows_ct(ct):
            return pd.DataFrame(dict(gene=canon[ct], gene_set=ct, set_col=ct_cols[ct]))
        cdir = os.path.join(hm_dir, "canonical_17celltypes")
        for i, ct in enumerate(canon, 1):
            if canon[ct]:
                heat_z(AVG, rows_ct(ct), cols, f"{tag}\n{ct}: canonical markers (z per gene)", f"{i:02d}_{safe_name(ct)}", cdir)
        heat_z(AVG, pd.concat([rows_ct(ct) for ct in canon], ignore_index=True), cols,
               f"{tag}\nall 17 cell types: canonical markers", "00_all_17celltypes", cdir)
        top_u = uq[uq.rank_unique <= TOP_UNIQUE_PLOT]
        if len(top_u):
            heat_z(AVG, pd.DataFrame(dict(gene=top_u.gene.values, gene_set="unique: " + top_u.cluster.values,
                                          set_col=[cols[c] for c in top_u.cluster])), cols,
                   f"{tag}\ntop {TOP_UNIQUE_PLOT} unique genes per cluster", "unique_top_genes_all_clusters",
                   os.path.join(hm_dir, "unique_genes"))

        # 4i. dot plots at every cap
        DOT = dict(avg_expm1=AVGE, pct=PCT)
        for cap in DOT_CAPS:
            to = os.path.join(out, f"dotplot_{cap}%")
            d_tmp = os.path.join(out, f"dotplot_{cap}pct")
            exp = [f"{i:02d}_{safe_name(ct)}.tiff" for i, ct in enumerate(canon, 1) if canon[ct]]
            exp += [os.path.join("unique_genes_per_cluster", f"cluster_{k}.tiff") for k in lv
                    if ((uq.cluster == k) & (uq.rank_unique <= TOP_UNIQUE_PLOT)).any()]
            if len(top_u):
                exp.append(os.path.join("unique_genes_per_cluster", "00_all_clusters.tiff"))
            if os.path.isdir(to) and all(have(os.path.join(to, e)) for e in exp):
                msg(f"  dotplot_{cap}% already complete - skipped")
                continue
            if os.path.isdir(to):                       # incomplete or old: move back, keep the plots that are fine
                if os.path.isdir(d_tmp):
                    shutil.rmtree(d_tmp)
                os.rename(to, d_tmp)
            mkdir(d_tmp)
            mkdir(d_tmp, "unique_genes_per_cluster")
            for i, ct in enumerate(canon, 1):
                dot_plot(DOT, canon[ct], lv, cap, f"{tag}: {ct} canonical markers (cap {cap}%)",
                         f"{len(canon[ct])} of {canon_n[ct]} markers on the panel, list order",
                         os.path.join(d_tmp, f"{i:02d}_{safe_name(ct)}.tiff"))
            for k in lv:
                g = uq.gene[(uq.cluster == k) & (uq.rank_unique <= TOP_UNIQUE_PLOT)].tolist()
                if g:
                    dot_plot(DOT, g, lv, cap, f"{tag}: cluster {k} unique genes (cap {cap}%)",
                             f"top {len(g)} unique genes (higher than in every other cluster), ranked by score",
                             os.path.join(d_tmp, "unique_genes_per_cluster", f"cluster_{k}.tiff"))
            if len(top_u):
                dot_plot(DOT, top_u.gene.tolist(), lv, cap, f"{tag}: unique genes, all clusters (cap {cap}%)",
                         f"each cluster in turn ({', '.join(lv)}), top {TOP_UNIQUE_PLOT}",
                         os.path.join(d_tmp, "unique_genes_per_cluster", "00_all_clusters.tiff"))
            to = os.path.join(out, f"dotplot_{cap}%")
            if os.path.isdir(to):
                shutil.rmtree(to)
            os.rename(d_tmp, to)
        msg("  dot plots done")

        # 4j. where is each cluster
        f_ll = os.path.join(out, f"UMAP_InSituType_logliks_coords_NN{LL_UMAP_NEIGHBORS}.csv")
        ul = None
        if have(f_ll):
            t = pd.read_csv(f_ll)
            if t.cell_id.astype(str).tolist() == cells.tolist():
                ul = t[["UMAP_1", "UMAP_2"]].values
        if ul is None:
            import umap
            ll = res["logliks"] - res["logliks"].max(1, keepdims=True)
            ll[ll < -50] = -50
            try:
                ul = umap.UMAP(n_neighbors=int(max(2, min(LL_UMAP_NEIGHBORS, ll.shape[0] - 1))), min_dist=0.3, spread=2, repulsion_strength=5,
                               random_state=SEED).fit_transform(ll)
            except Exception as e:
                msg(f"NOTE: log-likelihood UMAP failed ({e}); flightpath positions used instead")
                ul = cellpos.copy()
            pd.DataFrame(dict(cell_id=cells, UMAP_1=ul[:, 0], UMAP_2=ul[:, 1])).to_csv(f_ll, index=False)
        RESUME["umap_ref"] = max(RESUME["umap_ref"], os.path.getmtime(f_ll))
        loc = mkdir(out, "08_cluster_location")
        maps = {"Flightpath": cellpos, "UMAP_InSituType_logliks": ul, "UMAP_expression": um, "Tissue_xy": xy}
        for mp, cxy in maps.items():
            md_ = mkdir(loc, mp)
            mkdir(md_, "per_cluster")
            map_all(cxy[:, 0], cxy[:, 1], clust, cols, lv, f"{tag}\n{mp}: all clusters", os.path.join(md_, f"A_all_clusters_{mp}.tiff"))
            map_grid(cxy[:, 0], cxy[:, 1], clust, cols, lv, f"{tag}\n{mp}: one panel per cluster", os.path.join(md_, f"B_grid_{mp}.tiff"))
            for k in lv:
                map_focus(cxy[:, 0], cxy[:, 1], clust, k, f"{tag}\n{mp}: where is cluster {k}",
                          os.path.join(md_, "per_cluster", f"C_where_is_cluster_{k}_{mp}.tiff"))
        sec_tab = pd.DataFrame(dict(section=section, cluster=clust)).groupby(["section", "cluster"]).size().rename("N").reset_index()
        sec_tab["pct_of_section"] = np.round(100 * sec_tab.N / sec_tab.groupby("section").N.transform("sum"), 2)
        sec_tab["pct_of_cluster"] = np.round(100 * sec_tab.N / sec_tab.groupby("cluster").N.transform("sum"), 2)
        sec_tab = sec_tab.sort_values(["cluster", "section"])
        sec_tab.to_csv(os.path.join(loc, "cells_per_cluster_per_section.csv"), index=False)

        # 4k. key, Excel summary, parameters
        key.to_csv(os.path.join(out, "cluster_key_and_counts.csv"), index=False)
        with pd.ExcelWriter(os.path.join(out, "cluster_summary.xlsx")) as xw:
            key.to_excel(xw, sheet_name="cluster_key", index=False)
            sug.to_excel(xw, sheet_name="suggested_celltype", index=False)
            n_uq.to_excel(xw, sheet_name="n_marker_genes", index=False)
            sec_tab.to_excel(xw, sheet_name="cells_per_cluster_section", index=False)
            cct.to_excel(xw, sheet_name="cells_per_cluster_condition", index=False)
        import platform
        import sklearn
        import scipy
        import umap as umap_pkg
        params = [("input_rds", a.input), ("label", run_label), ("output_dir", a.output), ("n_candidates", ",".join(map(str, n_candidates))),
                  ("n_used", n_k),
                  ("n_rule", f"evidence: z>={EVID_MIN_Z} ARI>={EVID_MIN_ARI} distinct>={EVID_MIN_DISTINCT}" if a.n_override is None else "--n-override"),
                  ("evid_train_test_cells", f"{a.train_cells}/{a.test_cells}"),
                  ("background", f"own slope per section ({len(slopes)} sections): " + "; ".join(f"{s}={v:.3g}" for s, v in slopes.items())),
                  ("n_cells", len(cells)), ("cells_per_condition", "; ".join(f"{c}={int((condition == c).sum())}" for c in conds)), ("n_genes", len(panel_genes)), ("n_genes_clustering", f"{len(genes_cluster)} (ALL genes)"),
                  ("cohort_columns", ";".join(cohort_cols) if cohort_cols else "none"),
                  ("n_cohorts", 1 if cohort is None else len(np.unique(cohort))), ("neg_assay", neg_assay),
                  ("control_probes_removed", int(ctrl.sum())),
                  ("findallmarkers", f"wilcox only.pos logfc>={FAM_LOGFC} min.pct>={FAM_MIN_PCT} padj<{PADJ_MAX}"),
                  ("unique_rule", f"beats every other cluster (padj<{PADJ_MAX}, log2FC>={UNIQUE_MIN_LOGFC}) and pct>={UNIQUE_MIN_RATIO}x max other; pairwise max {PAIRWISE_MAX_CELLS} cells/cluster"),
                  ("umap", f"expression UMAP: {UMAP_SET['n_variable_features']} variable genes, {UMAP_SET['n_pcs']} PCs, "
                           f"{UMAP_SET['n_neighbors']} neighbours (capped below n cells); log-likelihood UMAP: {LL_UMAP_NEIGHBORS} neighbours"),
                  ("dotplot_caps_pct", ",".join(map(str, DOT_CAPS))), ("canonical_markers_file", a.markers),
                  ("clustering", "Python re-implementation of InSituType unsupervised (NB size 10, per-cell bg, cohorts) " + json.dumps(IST)),
                  ("python", platform.python_version()), ("numpy", np.__version__), ("scipy", scipy.__version__),
                  ("pandas", pd.__version__), ("scikit-learn", sklearn.__version__),
                  ("umap-learn", getattr(umap_pkg, "__version__", "unknown")), ("seed", SEED)]
        pd.DataFrame(params, columns=["parameter", "value"]).to_csv(os.path.join(out, "parameters.csv"), index=False)
        msg("Done ->", out)

    msg("All done ->", a.output)


if __name__ == "__main__":
    main()
