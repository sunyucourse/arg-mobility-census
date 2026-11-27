"""H1b stage 2, step 2: DIAMOND resource measurement on a ~1% shard.

Measurement only. No full-database build, no origin inference.
Shard: 2,000 genomes subsampled (PCG64 seed 23202) from the D1a pilot-5000
(itself PCG64 seed 23201 from 199,923 representatives). Queries: <=100 real
ARG protein records (PCG64 seed 23203) from CARD-coverable groups per the
frozen v2 mapping. Searcher: frozen ARG-QC template (DIAMOND 2.1.13).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

PILOT_PARQUET = Path("/mnt/results/D1a_v1.0/pilot/pilot_genomes_seed23201.parquet")
PILOT_FASTA_DIR = Path("/mnt/results/D1a_v1.0/pilot/tool_inputs")
CATALOG_DIR = Path("/mnt/results/D1a_v1.0/protein_catalog")
MATCHED_TSV = Path("/mnt/results/03_H1b_stage1_name_mapping_v2/matched_reference_records.tsv")
CARD_PROTEIN_FASTA = Path(
    "/mnt/results/02_phase2_reference_acquisition/raw/CARD/v4.0.2/protein_fasta_protein_homolog_model.fasta"
)
DIAMOND = "/workspace/d1a-arg-qc/bin/diamond"

SHARD_N_GENOMES = 2000
SHARD_SEED = 23202
QUERY_N = 100
QUERY_SEED = 23203

# frozen ARG-QC blastp template (annotation_protocol_lock.json, arg_qc section)
BLASTP_FROZEN_ARGS = [
    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend",
    "qlen", "sstart", "send", "slen", "evalue", "bitscore",
    "--sensitive", "--id", "80", "--query-cover", "80",
    "--max-target-seqs", "0", "--max-hsps", "1", "--evalue", "0.001",
    "--masking", "0", "--threads", "2",
]


def utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def fingerprint(path: Path) -> dict:
    data = Path(path).read_bytes()
    return {"bytes": len(data), "md5": hashlib.md5(data).hexdigest(),
            "sha256": hashlib.sha256(data).hexdigest()}


def save_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n")


def save_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def select_shard_genomes(n: int = SHARD_N_GENOMES, seed: int = SHARD_SEED) -> pd.DataFrame:
    """Fixed-seed subsample of pilot genomes; returns pilot rows in pilot_order."""
    pilot = pd.read_parquet(PILOT_PARQUET)
    rng = np.random.Generator(np.random.PCG64(seed))
    idx = np.sort(rng.choice(len(pilot), size=n, replace=False))
    return pilot.iloc[idx].sort_values("pilot_order").reset_index(drop=True)


def concat_shard_fastas(genome_ids: list[str], out_path: Path) -> dict:
    """Concatenate pilot per-genome tool-input FASTAs into one shard FASTA."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n_files = n_proteins = n_letters = 0
    missing = []
    with open(out_path, "wb") as out:
        for gid in genome_ids:
            f = PILOT_FASTA_DIR / f"{gid}.faa"
            if not f.is_file():
                missing.append(gid)
                continue
            data = f.read_bytes()
            out.write(data)
            if not data.endswith(b"\n"):
                out.write(b"\n")
            n_files += 1
            for line in data.splitlines():
                if line.startswith(b">"):
                    n_proteins += 1
                else:
                    n_letters += len(line.strip())
    return {"genomes_requested": len(genome_ids), "genomes_found": n_files,
            "missing": missing, "proteins": n_proteins, "letters": n_letters,
            "fasta_bytes": out_path.stat().st_size}


def official_protein_count(shard_df: pd.DataFrame) -> dict:
    """Cross-check vs pilot parquet n_proteins_official (D1a already validated
    catalog counts against official per-genome counts; avoids rescanning 1,233
    catalog shards)."""
    return {"official_proteins_for_shard_genomes": int(shard_df.n_proteins_official.sum())}


def load_card_coverable_groups() -> list[str]:
    """ARG groups with >=1 CARD protein-homolog-model record in the v2 mapping."""
    m = pd.read_csv(MATCHED_TSV, sep="\t", low_memory=False)
    sub = m[m.source_file.str.contains("protein_fasta_protein_homolog_model", na=False)]
    return sorted(sub.ARG_group.unique()), sub


def select_arg_queries(n: int = QUERY_N, seed: int = QUERY_SEED) -> pd.DataFrame:
    """Fixed-seed selection of <=n CARD protein records from coverable groups."""
    groups, sub = load_card_coverable_groups()
    rng = np.random.Generator(np.random.PCG64(seed))
    take = min(n, len(sub))
    idx = np.sort(rng.choice(len(sub), size=take, replace=False))
    return sub.iloc[idx].reset_index(drop=True), groups


def extract_queries_by_ordinal(selected: pd.DataFrame, out_path: Path) -> dict:
    """Extract query sequences from the CARD protein FASTA by 1-based record ordinal."""
    wanted = {}
    for r in selected.itertuples():
        ordinal = int(str(r.record_key).rsplit("#", 1)[1])
        wanted[ordinal] = r.record_key
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n_written = 0
    letters = 0
    with open(CARD_PROTEIN_FASTA) as fh, open(out_path, "w") as out:
        ordinal = 0
        header = None
        seq_parts: list[str] = []

        def flush():
            nonlocal n_written, letters
            if header is not None and ordinal in wanted:
                seq = "".join(seq_parts)
                out.write(f">{wanted[ordinal]}\n{seq}\n")
                n_written += 1
                letters += len(seq)

        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                ordinal += 1
                header = line
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        flush()
    return {"queries_requested": len(wanted), "queries_written": n_written,
            "query_letters": letters, "fasta_bytes": out_path.stat().st_size}


_RUNNER = (
    "import resource,subprocess,sys,time,json;"
    "t0=time.monotonic();"
    "p=subprocess.run(sys.argv[1:]);"
    "el=time.monotonic()-t0;"
    "ru=resource.getrusage(resource.RUSAGE_CHILDREN);"
    "print(json.dumps({'returncode':p.returncode,'wall_seconds':round(el,3),"
    "'peak_rss_bytes':ru.ru_maxrss*1024}))"
)


def run_timed(cmd: list[str], log_path: Path) -> dict:
    """Run cmd in a fresh Python wrapper so RUSAGE_CHILDREN reflects only this
    child (ru_maxrss is a max over waited children). Returns wall time + peak RSS."""
    proc = subprocess.run(["python3", "-c", _RUNNER, *cmd], capture_output=True, text=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text("CMD: " + " ".join(cmd) + "\n\nWRAPPER_STDOUT:\n" + proc.stdout
                        + "\n\nWRAPPER_STDERR:\n" + proc.stderr)
    res = json.loads(proc.stdout.strip().splitlines()[-1])
    return res
