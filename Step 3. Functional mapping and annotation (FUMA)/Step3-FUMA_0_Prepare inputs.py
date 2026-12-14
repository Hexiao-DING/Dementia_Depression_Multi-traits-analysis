# ===============================================================
# Step 1. Load required packages and specify directories
# ===============================================================

from pathlib import Path
import pandas as pd
import zipfile

mtag_dir = Path.home() / "MTAG_results"
output_dir = Path.home() / "FUMA_inputs"
validation_dir = Path.home() / "FUMA_validation"

output_dir.mkdir(parents=True, exist_ok=True)
validation_dir.mkdir(parents=True, exist_ok=True)

pairs = ["DD_AD", "MDD_AD", "MADD_AD"]

columns = [
    "SNP", "CHR", "BP", "A1", "A2", "N",
    "mtag_beta", "mtag_se", "mtag_pval"
]

# ===============================================================
# Step 2. Prepare phenotype-specific FUMA input files
# ===============================================================

for pair in pairs:

    trait1, trait2 = pair.split("_")
    names = [f"{trait1}_{trait2}", f"{trait2}_{trait1}"]

    significant_snps = []

    for i, name in enumerate(names, start=1):

        input_file = mtag_dir / pair / f"mtag_results_trait_{i}.txt"
        output_file = output_dir / f"{name}.zip"

        n_snps = 0
        n_sig = 0

        with zipfile.ZipFile(
            output_file, "w", zipfile.ZIP_DEFLATED, compresslevel=2
        ) as archive:

            with archive.open(f"{name}.txt", "w") as fout:

                fout.write(("\t".join(columns) + "\n").encode())

                for chunk in pd.read_csv(
                    input_file,
                    sep="\t",
                    chunksize=100000,
                    dtype=str,
                    na_filter=False
                ):

                    # Export all MTAG variants
                    fout.write(
                        chunk[columns].to_csv(
                            sep="\t",
                            index=False,
                            header=False,
                            lineterminator="\n"
                        ).encode()
                    )

                    # Identify genome-wide significant variants
                    sig = chunk["mtag_pval"].astype(float) < 5e-8

                    n_snps += len(chunk)
                    n_sig += int(sig.sum())

                    if sig.any():
                        significant_snps.append(
                            chunk.loc[sig].assign(profile=i, pair=pair)
                        )

        # Retain profiles without significant variants for validation
        if n_sig == 0:
            output_file.replace(validation_dir / output_file.name)

        print(name, "Total SNPs:", n_snps, "Significant SNPs:", n_sig)

    # ===========================================================
    # Step 3. Export genome-wide significant variants
    # ===========================================================

    if significant_snps:
        pd.concat(significant_snps, ignore_index=True).to_csv(
            validation_dir / f"{pair}_hits.tsv",
            sep="\t",
            index=False
        )
