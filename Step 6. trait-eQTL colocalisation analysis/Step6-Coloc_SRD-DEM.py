# ============================================================
# Supplementary GWAS-eQTL colocalization analysis
# SRD–dementia (MDD_DEM), GTEx v7, GRCh37
# ============================================================

from pathlib import Path
import gzip
import io
import numpy as np
import pandas as pd

# -------------------- 1. Parameters --------------------

FILES = Path("D:/Projects_data&code/Stage1_bioinformatics_ADandDepression/Files")
GTEX = Path("Z:/Downloads/GTEx_v7_allpairs")

MTAG = FILES / "MTAG_results"
RAW = FILES / "Coloc_results/Raw_coloc_results"
OUT = FILES / "Coloc_results/GWAS_eQTL_allpairs_v7"
DEST = OUT / "with_SRD_DEM"

SUFFIX = ".allpairs.txt.gz"

WINDOW = 200000

P1 = 1e-4
P2 = 1e-4
P12 = 5e-6

MIN_TRAIT_PP = 0.70

PP = [f"PP.H{i}" for i in range(5)]

KEY = [
    "Pair", "GWAS", "Tissue",
    "Gene", "Target_SNP"
]

FIELDS = [
    "Pair", "GWAS", "Tissue", "Gene", "Gene_ID",
    "Target_SNP", "CHR", "BP", "nsnps",
    *PP, "candidate_variant", "candidate_snp",
    "candidate_snp_PP"
]


def check(condition, message):
    if not condition:
        raise ValueError(message)


# -------------------- 2. Read chromosome 19 data --------------------

# Both SRD–dementia candidate SNPs are located on chromosome 19.
# Read complete blocks of records to reduce memory requirements.

def read_chr19(path, columns, variants=None):

    opener = gzip.open if path.suffix == ".gz" else open
    parts = []

    with opener(path, "rb") as f:

        header = f.readline()

        while block := f.read(8 * 1024**2):

            block += f.readline()

            if variants is None:

                if b"\t19\t" not in block and b"\tchr19\t" not in block:
                    continue

            else:

                if b"\t19_" not in block:
                    continue

            d = pd.read_csv(
                io.BytesIO(header + block),
                sep="\t",
                usecols=columns,
                float_precision="round_trip"
            )

            if variants is None:

                d = d[d.CHR.astype(str).isin(["19", "chr19"])]

            else:

                d = d[d.variant_id.isin(variants)]

            if not d.empty:
                parts.append(d)

    check(parts, f"No matching variants in {path}")

    return pd.concat(parts, ignore_index=True)


# -------------------- 3. Match GRCh37 variants --------------------

# Allow exchanged allele order and strand complements for SNVs.
# Exclude variant identifiers mapping to multiple rsIDs.

def make_variant_map(d):

    complement = str.maketrans("ACGT", "TGCA")
    rows = []

    for s in d.itertuples(index=False):

        a = s.A1.upper()
        b = s.A2.upper()

        pairs = [(a, b), (b, a)]

        if a in set("ACGT") and b in set("ACGT"):

            ac = a.translate(complement)
            bc = b.translate(complement)

            pairs.extend([(ac, bc), (bc, ac)])

        for x, y in pairs:

            rows.append([
                f"19_{s.BP}_{x}_{y}_b37",
                s.SNP,
                s.BP,
                s.mtag_beta,
                s.mtag_se
            ])

    v = pd.DataFrame(
        rows,
        columns=["variant_id", "SNP", "BP", "beta", "se"]
    )

    v = v[v.groupby("variant_id").SNP.transform("nunique") == 1]

    return v.drop_duplicates("variant_id")


# -------------------- 4. Approximate Bayes factors --------------------

# Effect-size prior SD:
# 0.20 for case-control GWAS
# 0.15 for quantitative eQTL traits with sdY = 1

def log_abf(beta, se, prior_sd):

    variance = se.to_numpy() ** 2
    z = beta.to_numpy() / np.sqrt(variance)

    r = prior_sd**2 / (prior_sd**2 + variance)

    labf = 0.5 * (np.log(1.0 - r) + r * z * z)

    check(np.isfinite(labf).all(), "Invalid log ABF")

    return labf


def logsumexp(x):

    m = np.max(x)

    return m + np.log(np.exp(x - m).sum())


# -------------------- 5. Bayesian colocalization --------------------

# H0: Neither trait is associated.
# H1: Only the GWAS trait is associated.
# H2: Only gene expression is associated.
# H3: Two distinct causal variants.
# H4: One shared causal variant.

def coloc_abf(a, b):

    check(
        2 <= len(a) < 1 / max(P1, P2),
        "Check the number of shared variants and prior probabilities"
    )

    x = logsumexp(a)
    y = logsumexp(b)
    joint = logsumexp(a + b)

    # Exclude the shared-variant terms when calculating H3.

    if x + y > joint:

        off = x + y + np.log(-np.expm1(joint - (x + y)))

    else:

        # Direct off-diagonal summation when subtraction
        # is affected by numerical cancellation.

        left = np.r_[
            -np.inf,
            np.logaddexp.accumulate(b)[:-1]
        ]

        right = np.r_[
            np.logaddexp.accumulate(b[::-1])[::-1][1:],
            -np.inf
        ]

        off = logsumexp(a + np.logaddexp(left, right))

    hypotheses = np.array([
        0.0,
        np.log(P1) + x,
        np.log(P2) + y,
        np.log(P1 * P2) + off,
        np.log(P12) + joint
    ])

    pp = np.exp(hypotheses - logsumexp(hypotheses))

    snp_pp = np.exp(a + b - joint)

    check(abs(pp.sum() - 1) < 1e-10, "Invalid hypothesis posterior")
    check(abs(snp_pp.sum() - 1) < 1e-10, "Invalid SNP posterior")

    return pp, snp_pp


# -------------------- 6. Read stage-1 candidate SNPs --------------------

# MDD_DEM corresponds to SRD–dementia in the manuscript.
# MADD_DEM is included solely for implementation validation.

maps = {}
centers = {}

columns = [
    "SNP", "CHR", "BP", "A1", "A2",
    "mtag_beta", "mtag_se"
]

for pair in ["MDD_DEM", "MADD_DEM"]:

    raw = pd.read_csv(
        RAW / f"coloc_{pair}.csv",
        float_precision="round_trip"
    )

    targets = set(
        raw.loc[
            raw["PP.H4"] >= MIN_TRAIT_PP,
            "candidate_snp"
        ].dropna()
    )

    if pair == "MDD_DEM":

        check(
            targets == {"rs8106922", "rs405509"},
            "Unexpected SRD–dementia candidate SNPs"
        )

    else:

        targets = targets.intersection({"rs8106922"})

        check(targets, "Missing MADD_DEM validation SNP")

    for i, trait in enumerate(pair.split("_"), 1):

        path = MTAG / pair / f"mtag_results_trait_{i}.txt"

        d = read_chr19(path, columns)

        for target in sorted(targets):

            pos = d.loc[d.SNP == target, "BP"].unique()

            check(len(pos) == 1, f"Invalid position for {target}")

            bp = int(pos[0])

            check(
                centers.setdefault(target, bp) == bp,
                f"Inconsistent position for {target}"
            )

            w = d[(d.BP - bp).abs() <= WINDOW].copy()

            w = w.dropna(subset=columns)

            w = w[
                np.isfinite(w.mtag_beta)
                & np.isfinite(w.mtag_se)
                & (w.mtag_se > 0)
            ]

            maps[pair, trait, target, bp] = make_variant_map(w)

            print(pair, trait, target, bp, len(w))


# -------------------- 7. Read GTEx v7 allpairs --------------------

wanted = set().union(
    *(set(v.variant_id) for v in maps.values())
)

files = sorted(GTEX.rglob("*" + SUFFIX))

tissues = {
    f.name[:-len(SUFFIX)]: f
    for f in files
}

check(
    len(files) == 48 and len(tissues) == 48,
    "Expected 48 unique GTEx v7 tissue files"
)

records = []
snp_records = []


# -------------------- 8. GWAS-eQTL colocalization --------------------

for tissue, path in tissues.items():

    print(f"Processing {tissue}", flush=True)

    q = read_chr19(
        path,
        ["gene_id", "variant_id", "slope", "slope_se"],
        variants=wanted
    )

    q = q.dropna().drop_duplicates()

    q = q[
        np.isfinite(q.slope)
        & np.isfinite(q.slope_se)
        & (q.slope_se > 0)
    ]

    check(
        not q.duplicated(["gene_id", "variant_id"]).any(),
        f"Conflicting gene-variant records in {tissue}"
    )

    for (pair, trait, target, bp), v in maps.items():

        d = q.merge(v, on="variant_id", how="inner")

        d = d.sort_values(["gene_id", "variant_id"])

        gwas_abf = log_abf(d.beta, d.se, 0.20)
        eqtl_abf = log_abf(d.slope, d.slope_se, 0.15)

        groups = d.groupby("gene_id", sort=False).indices

        for gene, idx in groups.items():

            if len(idx) < 2:
                continue

            pp, snp_pp = coloc_abf(
                gwas_abf[idx],
                eqtl_abf[idx]
            )

            top = d.iloc[idx[snp_pp.argmax()]]

            records.append([
                pair,
                trait,
                tissue,
                gene,
                gene.split(".")[0],
                target,
                19,
                bp,
                len(idx),
                *pp,
                top.variant_id,
                top.SNP,
                snp_pp.max()
            ])

            # Save SNP-level posterior probabilities
            # for SRD–dementia tests meeting PP.H4 >= 0.70.

            if pair == "MDD_DEM" and pp[4] >= 0.70:

                s = d.iloc[idx][["variant_id", "BP", "SNP"]].copy()

                s.columns = ["snp", "position", "rsID"]

                s["SNP.PP.H4"] = snp_pp
                s["Pair"] = pair
                s["GWAS"] = trait
                s["Tissue"] = tissue
                s["Gene"] = gene
                s["Target_SNP"] = target

                snp_records.append(s)


results = pd.DataFrame(records, columns=FIELDS)


# -------------------- 9. Validate against coloc.abf() --------------------

# Compare all available MADD_DEM tests for rs8106922
# with the original R-based results across 48 tissues.

original = pd.read_csv(
    OUT / "coloc_GWAS_eQTL_all.csv",
    float_precision="round_trip"
)

check(
    original.Pair.nunique() == 9
    and not original.Pair.eq("MDD_DEM").any(),
    "Check the original nine-pair results"
)

reference = original[
    (original.Pair == "MADD_DEM")
    & (original.Target_SNP == "rs8106922")
].copy()

control = results[
    results.Pair == "MADD_DEM"
].copy()

reference = reference.set_index(KEY).sort_index()
control = control.set_index(KEY).sort_index()

check(
    reference.index.is_unique
    and control.index.is_unique
    and reference.index.equals(control.index),
    "Validation test identifiers differ"
)

for col in [
    "Gene_ID", "CHR", "BP", "nsnps",
    "candidate_variant", "candidate_snp"
]:

    check(
        control[col].equals(reference[col]),
        f"Validation failed for {col}"
    )

statistics = PP + ["candidate_snp_PP"]

errors = (
    control[statistics] - reference[statistics]
).abs()

check(
    (errors.to_numpy() < 1e-9).all(),
    "Posterior probability validation failed"
)

check(
    ((control["PP.H4"] >= 0.70)
     == (reference["PP.H4"] >= 0.70)).all(),
    "Inconsistent colocalization classification"
)

print("Validation tests:", len(control))
print("Maximum absolute PP.H4 error:", errors["PP.H4"].max())


# -------------------- 10. Merge final results --------------------

# Retain only the supplementary SRD–dementia results.
# MADD_DEM validation records are excluded from the final merge.

srd = results[
    results.Pair == "MDD_DEM"
].copy()

srd = srd.sort_values([
    "Tissue", "Target_SNP", "Gene", "GWAS"
])

check(
    srd.groupby(["Tissue", "Target_SNP", "GWAS"]).ngroups == 192,
    "Incomplete SRD–dementia analysis"
)

check(
    list(original.columns) == FIELDS,
    "Inconsistent output columns"
)

combined = pd.concat(
    [original, srd],
    ignore_index=True
)

check(
    not combined.duplicated(KEY).any(),
    "Duplicate colocalization tests detected"
)

posterior = combined[PP].to_numpy()

check(
    ((posterior >= 0) & (posterior <= 1)).all()
    and np.allclose(posterior.sum(axis=1), 1, rtol=0, atol=1e-9),
    "Invalid posterior probabilities"
)


# -------------------- 11. Export results --------------------

DEST.mkdir(parents=True, exist_ok=True)

display = combined[combined["PP.H4"] > 0.50]

prioritized = combined[combined["PP.H4"] >= 0.70]

srd.to_csv(
    DEST / "coloc_MDD_DEM_QTL.csv",
    index=False
)

if snp_records:

    pd.concat(snp_records, ignore_index=True).to_csv(
        DEST / "coloc_MDD_DEM_SNP.csv.gz",
        index=False
    )

errors.to_csv(
    DEST / "srd_control_abs_errors.csv"
)

combined.to_csv(
    DEST / "coloc_GWAS_eQTL_all.csv",
    index=False
)

display.to_csv(
    DEST / "coloc_GWAS_eQTL_display.csv",
    index=False
)

prioritized.to_csv(
    DEST / "coloc_GWAS_eQTL_PP70.csv",
    index=False
)

print("SRD–dementia tests:", len(srd))
print("Total tests:", len(combined))
print("PP.H4 > 0.50:", len(display))
print("PP.H4 >= 0.70:", len(prioritized))
print("Prioritized genes:", prioritized.Gene_ID.nunique())
