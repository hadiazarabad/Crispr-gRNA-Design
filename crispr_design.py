import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from Bio.Seq import Seq
import requests
from scipy import stats

DATA_DIR = Path("data")
RESULTS_DIR = Path("results")
DOENCH_URL = (
    "https://raw.githubusercontent.com/MicrosoftResearch/Azimuth/master/"
    "azimuth/data/FC_plus_RES_withPredictions.csv"
)
DOENCH_FILE = DATA_DIR / "doench2016_full.csv"
HPRT1_FASTA = DATA_DIR / "hprt1_sequence.fasta"
HPRT1_SEQUENCES = (
    "https://rest.ensembl.org/sequence/id/ENSG00000165704"
    "?type=genomic&content-type=text/plain"
)
PAM = "NGG"
GRNA_LENGTH = 20
MIN_GC, MAX_GC = 40, 60
MAX_MISMATCHES = 3


def download_file(url: str, destination: Path) -> None:
    if destination.exists(): return
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    destination.write_bytes(response.content)

def ensure_inputs() -> None:
    DATA_DIR.mkdir(exist_ok=True)
    RESULTS_DIR.mkdir(exist_ok=True)

    download_file(DOENCH_URL, DOENCH_FILE)
    if not HPRT1_FASTA.exists():
        response = requests.get(HPRT1_SEQUENCES, timeout=60)
        response.raise_for_status()
        sequence = response.text.replace("\n", "").strip().upper()
        with HPRT1_FASTA.open("w") as handle:
            handle.write(">ENSG00000165704_HPRT1\n")
            for i in range(0, len(sequence), 60):
                handle.write(sequence[i:i + 60] + "\n")

def load_target_sequence(fasta_file: Path):
    record = next(SeqIO.parse(fasta_file, "fasta"))
    sequence = str(record.seq).upper()
    return sequence, record.id

def find_pam_sites(sequence: str, pam: str = PAM):
    pam_pattern = pam.replace("N", "[ACGT]")
    matches = []
    for match in re.finditer(pam_pattern, sequence):
        matches.append({
            "position": match.start(),
            "strand": "+",
            "pam_sequence": match.group(),
        })
    reverse = str(Seq(sequence).reverse_complement())
    for match in re.finditer(pam_pattern, reverse):
        pos = len(sequence) - match.end()
        matches.append({
            "position": pos,
            "strand": "-",
            "pam_sequence": match.group(),
        })
    return pd.DataFrame(matches)

def design_grnas(
    sequence: str,
    pam_sites: pd.DataFrame,
    grna_length: int = GRNA_LENGTH
):
    records = []
    for _, site in pam_sites.iterrows():
        pos = int(site["position"])
        strand = site["strand"]
        if strand == "+":
            start = pos - grna_length
            if start < 0:
                continue
            spacer = sequence[start:pos]
            if len(spacer) != grna_length:
                continue
        else:
            end = pos + grna_length
            if end > len(sequence):
                continue
            spacer = str(Seq(sequence[pos:end]).reverse_complement())
            if len(spacer) != grna_length:
                continue
        records.append({
            "grna_sequence": spacer,
            "pam_sequence": site["pam_sequence"],
            "position": pos if strand == "+" else pos,
            "strand": strand,
            "full_target": spacer + site["pam_sequence"],
        })
    return pd.DataFrame(records)

def calculate_gc_content(sequence: str):
    gc = sequence.count("G") + sequence.count("C")
    return (gc / len(sequence)) * 100


def score_on_target_efficiency(seq: str):
    score = 50
    if seq[-1] == "G":
        score += 10
    if "TTTT" in seq:
        score -= 15
    if seq[0] == "G":
        score += 5
    seed_gc = calculate_gc_content(seq[:5])
    if seed_gc > 60:
        score -= 10
    elif seed_gc < 40:
        score -= 5
    return max(0, min(100, score))

def filter_grnas(grnas: pd.DataFrame):
    grnas = grnas.copy()
    grnas["gc_content"] = grnas["grna_sequence"].apply(calculate_gc_content)
    mask = (grnas["gc_content"] >= MIN_GC) & (grnas["gc_content"] <= MAX_GC)
    filtered = grnas.loc[mask].copy()
    filtered["efficiency_score"] = filtered["grna_sequence"].apply(score_on_target_efficiency)
    return filtered

def load_doench_hprt1():
    df = pd.read_csv(DOENCH_FILE)
    df = df[df["Target gene"].str.upper() == "HPRT1"].copy()
    df["grna_sequence"] = df["30mer"].str[4:24].str.upper()
    df["pam_sequence"] = df["30mer"].str[24:27].str.upper()
    df = df[df["pam_sequence"].str.endswith("GG")]
    df = df.rename(columns={
        "Percent Peptide": "percent_peptide",
        "predictions": "azimuth_prediction",
    })
    df = df[["grna_sequence", "pam_sequence", "percent_peptide", "azimuth_prediction"]]
    return df.drop_duplicates(subset=["grna_sequence", "pam_sequence"])

def find_off_targets(
    grna_seq: str, 
    genome: dict[str, str], 
    max_mismatches: int = MAX_MISMATCHES
):
    count = 0
    length = len(grna_seq)
    for seq in genome.values():
        for i in range(len(seq) - length + 1):
            window = seq[i:i + length]
            mismatches = sum(1 for a, b in zip(grna_seq, window) if a != b)
            if 0 < mismatches <= max_mismatches:
                count += 1
    return count

def compute_off_targets(grnas: pd.DataFrame, genome_file: Path):
    genome = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(genome_file, "fasta")}
    grnas = grnas.copy()
    off_counts = []
    for seq in grnas["grna_sequence"]:
        off_counts.append(find_off_targets(seq, genome))
    grnas["off_target_count"] = off_counts
    return grnas

def normalise_scores(series: pd.Series):
    rng = series.max() - series.min()
    if rng == 0:
        return pd.Series(np.ones(len(series)), index=series.index)
    return (series - series.min()) / rng

def rank_grnas(grnas: pd.DataFrame):
    grnas = grnas.copy()
    grnas["eff_norm"] = normalise_scores(grnas["efficiency_score"])
    spec_norm = 1 - grnas["off_target_count"] / grnas["off_target_count"].max()
    spec_norm.replace([np.inf, -np.inf], 1.0, inplace=True)
    spec_norm.fillna(1.0, inplace=True)
    grnas["spec_norm"] = spec_norm
    grnas["combined_score"] = (0.6 * grnas["eff_norm"] + 0.4 * grnas["spec_norm"]) * 100
    return grnas.sort_values("combined_score", ascending=False)

def merge_with_experimental(design_df: pd.DataFrame, experimental_df: pd.DataFrame):
    merged = design_df.merge(experimental_df, on=["grna_sequence", "pam_sequence"], how="inner")
    merged.sort_values("combined_score", ascending=False, inplace=True)
    return merged

def compute_correlations(merged: pd.DataFrame):
    correlations = {}
    if len(merged) >= 2:
        correlations["pearson_percent"] = stats.pearsonr(merged["efficiency_score"], merged["percent_peptide"])[0]
        correlations["spearman_percent"] = stats.spearmanr(merged["efficiency_score"], merged["percent_peptide"])[0]
        correlations["pearson_azimuth"] = stats.pearsonr(merged["efficiency_score"], merged["azimuth_prediction"])[0]
    else:
        correlations["pearson_percent"] = np.nan
        correlations["spearman_percent"] = np.nan
        correlations["pearson_azimuth"] = np.nan
    return correlations

def scatter_plot(merged: pd.DataFrame, correlations: dict[str, float]):
    plt.figure(figsize=(7, 6))
    sns.regplot(data=merged, x="efficiency_score", y="percent_peptide", scatter_kws={"s": 60}, line_kws={"color": "black"})
    plt.xlabel("Pipeline Efficiency Score")
    plt.ylabel("Measured % Peptide (Doench 2016)")
    plt.title("HPRT1 sgRNAs: Pipeline vs Experimental Activity")
    annotation = (
        f"Pearson r = {correlations['pearson_percent']:.2f}\n"
        f"Spearman ρ = {correlations['spearman_percent']:.2f}"
    )
    plt.text(
        0.05, 0.95, annotation, transform=plt.gca().transAxes, 
        va="top", ha="left", fontsize=10,
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.6)
    )
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "hprt1_pipeline_vs_experiment.png", dpi=300)
    plt.close()

def ranking_plot(merged: pd.DataFrame):
    top = merged.sort_values("percent_peptide", ascending=False).head(10)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.barh(top["grna_sequence"], top["percent_peptide"], color="#d73027", alpha=0.7, label="% Peptide")
    ax.scatter(top["percent_peptide"], top["grna_sequence"], color="#d73027")
    ax.scatter(top["combined_score"], top["grna_sequence"], color="#1a9641", label="Combined Score")
    ax.set_xlabel("Score")
    ax.set_ylabel("gRNA (Top Experimental)")
    ax.set_title("Top HPRT1 sgRNAs: Experimental vs Pipeline Score")
    ax.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "hprt1_ranking_comparison.png", dpi=300)
    plt.close()

def off_target_plot(grnas: pd.DataFrame):
    plt.figure(figsize=(7, 6))
    sns.scatterplot(
        data=grnas, 
        x="efficiency_score", y="off_target_count", 
        size="combined_score",
        hue="combined_score", palette="viridis", sizes=(20, 200)
    )
    plt.xlabel("Efficiency Score")
    plt.ylabel(f"Off-target counts (≤{MAX_MISMATCHES} mismatches)")
    plt.title("HPRT1 sgRNA Efficiency vs Specificity")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "hprt1_offtarget_landscape.png", dpi=300)
    plt.close()

ensure_inputs()
sequence, seq_id = load_target_sequence(HPRT1_FASTA)
pam_sites = find_pam_sites(sequence)
designed = design_grnas(sequence, pam_sites)
designed = filter_grnas(designed)
designed = compute_off_targets(designed, HPRT1_FASTA)
ranked = rank_grnas(designed)
experimental = load_doench_hprt1()
merged = merge_with_experimental(ranked, experimental)
correlations = compute_correlations(merged)
ranked.to_csv(RESULTS_DIR / "hprt1_grna_design.csv", index=False)
merged.to_csv(RESULTS_DIR / "hprt1_design_with_doench.csv", index=False)
scatter_plot(merged, correlations)
ranking_plot(merged)
off_target_plot(ranked)

