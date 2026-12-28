#!/usr/bin/env python3
"""Fetch real libraries, sample synchronized pairs, and remove temporary originals."""
import argparse
import gzip
import hashlib
import json
import random
import subprocess
import tempfile
import time
from itertools import zip_longest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VARIANTS = {
    "rnaseq": "rnaseq", "wgbs": "wgbs", "wgbs_full": "wgbs",
    "chipseq": "chip_cr", "chipseq_se": "chip_cr", "cutrun": "chip_cr",
    "atacseq_macs3": "atacseq", "atacseq_genrich": "atacseq",
}


def fixture_selection(catalog, variants):
    categories = {mode if mode in ("atacseq", "wgbs") else variant.removesuffix("_se")
                  for variant in variants for mode in [VARIANTS[variant]]}
    references = set()
    for variant in variants:
        if variant == "rnaseq":
            references.update(("rnaseq/genome.fa", "rnaseq/transcriptome.fa", "rnaseq/genes.gtf"))
        elif variant in ("wgbs", "wgbs_full"):
            references.add("tair10/genome.fa" if variant == "wgbs_full" else "wgbs/genome.fa")
        else:
            references.add("yeast/genome.fa")
            if VARIANTS[variant] == "chip_cr":
                references.add("yeast/genes.bed")
    return ([sample for sample in catalog["samples"] if sample["category"] in categories],
            [reference for reference in catalog["references"] if reference["path"] in references])


def digest(path, algorithm="sha256"):
    result = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def fetch(url, path):
    command = [
        "curl", "-L", "-f", "-sS", "--connect-timeout", "20", "--max-time", "180",
        "--max-filesize", str(100 * 1024 * 1024), "-o", str(path),
    ]
    if not url.startswith("https://ftp.sra.ebi.ac.uk/"):
        subprocess.run(command + ["--retry", "2", "--retry-all-errors", url], check=True)
        return

    # Resume only partial data from this invocation. Callers verify the final digest.
    resume = False
    for attempt in range(8):
        args = command + ["--http1.1"]
        if resume:
            args += ["--continue-at", "-"]
        try:
            subprocess.run(args + [url], check=True)
            return
        except subprocess.CalledProcessError as error:
            if attempt == 7 or error.returncode not in {5, 6, 7, 18, 22, 28, 33, 35, 52, 55, 56}:
                raise
            # A server ignoring Range makes curl exit 33. Restart from zero.
            resume = error.returncode != 33 and path.exists() and path.stat().st_size > 0
            delay = min(2 ** attempt, 30)
            print(f"ENA curl exit {error.returncode}, retrying {path.name} in {delay}s "
                  f"(resume={resume})", flush=True)
            time.sleep(delay)


def verify_source(path, expected_sha256):
    observed = digest(path)
    if observed != expected_sha256:
        raise ValueError(f"Source SHA-256 mismatch: {path}; expected {expected_sha256}, found {observed}")
    return observed


def records(path):
    with gzip.open(path, "rb") as handle:
        while header := handle.readline():
            seq, plus, quality = (handle.readline() for _ in range(3))
            if (not header.startswith(b"@") or not plus.startswith(b"+")
                    or not quality.endswith(b"\n") or len(seq.rstrip()) != len(quality.rstrip())):
                raise ValueError(f"Invalid FASTQ record in {path}")
            yield (header, seq, plus, quality)


def read_id(record):
    name = record[0].split()[0]
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def write_fastq(path, records_to_write):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            for record in records_to_write:
                handle.writelines(record)


def sample_pair(paths, count, seed, outpaths):
    rng = random.Random(seed)
    reservoir = []
    total = 0
    for index, pair in enumerate(zip_longest(*(records(path) for path in paths))):
        if None in pair or read_id(pair[0]) != read_id(pair[1]):
            raise ValueError(f"Unsynchronized mates at record {index + 1}: {paths}")
        total = index + 1
        if index < count:
            reservoir.append((index, pair))
        else:
            slot = rng.randrange(index + 1)
            if slot < count:
                reservoir[slot] = (index, pair)
    if total <= count:
        raise ValueError(f"Need more than {count} source pairs, found {total}")
    reservoir.sort(key=lambda item: item[0])
    for mate, path in enumerate(outpaths):
        write_fastq(path, (pair[mate] for _, pair in reservoir))
    return total


def atac_run_paths(sample, run):
    return [ROOT / "fastqs" / "atacseq" / "split_runs" / f"{sample}__{run}_R{mate}.fastq.gz"
            for mate in (1, 2)]


def split_atac_runs(catalog):
    """Partition real pairs into two software run fixtures, without duplicating reads."""
    evidence = []
    for sample in catalog["samples"]:
        if sample["category"] != "atacseq":
            continue
        name = sample["sample"]
        for offset, run in enumerate(("part1", "part2")):
            outputs = atac_run_paths(name, run)
            if any(path.exists() for path in outputs):
                raise FileExistsError(f"Split fixture already exists: {outputs}")
            outputs[0].parent.mkdir(parents=True, exist_ok=True)
            for mate, output in enumerate(outputs, 1):
                source = ROOT / "fastqs" / "atacseq" / f"{name}_R{mate}.fastq.gz"
                write_fastq(output, (record for i, record in enumerate(records(source)) if i % 2 == offset))
            evidence.append({"sample": name, "run": run, "method": "alternating synchronized pairs",
                             "pairs": sum(1 for _ in records(outputs[0])),
                             "output_sha256": {str(p.relative_to(ROOT)): digest(p) for p in outputs}})
    return evidence


def prepared_paths(catalog, variants):
    """List the prepared inputs needed by the selected fixture variants."""
    samples, references = fixture_selection(catalog, variants)
    paths = [ROOT / "fastqs" / sample["category"] / f"{sample['sample']}_R{mate}.fastq.gz"
             for sample in samples for mate in (1, 2)]
    paths.extend(ROOT / "references" / reference["path"] for reference in references)
    if "rnaseq" in variants:
        paths.append(ROOT / "references/rnaseq/genes.bed12")
    if "atacseq_macs3" in variants:
        for sample in samples:
            if sample["category"] == "atacseq":
                for run in ("part1", "part2"):
                    paths.extend(atac_run_paths(sample["sample"], run))
    return paths


def prepared_checksums(catalog, variants):
    return {path.relative_to(ROOT).as_posix(): digest(path) for path in prepared_paths(catalog, variants)}


def verify_prepared(catalog, variants, provenance):
    """Require the exact selected inputs and the hashes recorded at preparation."""
    report = json.loads(provenance.read_text())
    if not isinstance(report, dict):
        raise ValueError(f"Invalid prepared fixture provenance: {provenance}")
    expected = report.get("prepared_sha256")
    paths = prepared_paths(catalog, variants)
    if report.get("seed") != catalog["seed"] or not isinstance(expected, dict) or (
        set(expected) != {path.relative_to(ROOT).as_posix() for path in paths}
    ):
        raise ValueError(f"Prepared fixture provenance does not match selected inputs: {provenance}")
    for path in paths:
        key = path.relative_to(ROOT).as_posix()
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"Missing or invalid prepared fixture input: {path}")
        verify_source(path, expected[key])


def make_configs(catalog, variants=None):
    import copy
    import yaml  # Already provided by the committed Pixi environment.

    base = yaml.safe_load((ROOT.parent / "config/config.yaml").read_text())
    configs = ROOT / "configs"
    configs.mkdir(exist_ok=True)
    for variant in VARIANTS if variants is None else variants:
        mode = VARIANTS[variant]
        category = mode if mode in ("atacseq", "wgbs") else variant.removesuffix("_se")
        config = {"pipeline": mode, **{key: {} for key in ("rnaseq", "wgbs", "chip_cr", "atacseq")}}
        section = copy.deepcopy(base[mode])
        for key in section:
            if key.endswith("_dir"):
                section[key] = str(ROOT / "work" / variant / key)
        refcategory = "yeast" if mode in ("chip_cr", "atacseq") else mode
        section["ref_genome"] = str(ROOT / "references" / refcategory / "genome.fa")
        if variant == "wgbs_full":
            # Bismark indexes every FASTA in a directory: keep full and small genomes apart.
            section["ref_genome"] = str(ROOT / "references/tair10/genome.fa")
        section["raw_fastqs_dir"] = str(ROOT / "fastqs" / category)
        section["samples_info"] = {}
        for sample in catalog["samples"]:
            if sample["category"] != category:
                continue
            stem = ROOT / "fastqs" / category / sample["sample"]
            info = {"R1": str(stem) + "_R1.fastq.gz", "type": "SE" if variant.endswith("_se") else "PE"}
            if info["type"] == "PE":
                info["R2"] = str(stem) + "_R2.fastq.gz"
            if variant == "atacseq_macs3":
                info = {"type": "PE", "library": f"{sample['sample']}.library", "runs": {}}
                for run in ("part1", "part2"):
                    r1, r2 = atac_run_paths(sample["sample"], run)
                    info["runs"][run] = {
                        "R1": str(r1), "R2": str(r2),
                        "read_group": {"id": f"{sample['sample']}.{run}",
                                       "sample": sample["sample"], "library": info["library"],
                                       "platform": "ILLUMINA", "platform_unit": f"{sample['sample']}.{run}.unit"},
                    }
            section["samples_info"][sample["sample"]] = info
        section.setdefault("picard", {})["java_opts"] = "-Xmx1g"
        if mode == "rnaseq":
            section["transcriptome_fasta"] = str(ROOT / "references/rnaseq/transcriptome.fa")
            section["kallisto_index"] = str(ROOT / "work" / variant / "kallisto_index/transcriptome.idx")
            Path(section["kallisto_index"]).parent.mkdir(parents=True, exist_ok=True)
            section["kallisto"] = {"extra_args": "--bootstrap-samples=2 --seed=42"}
            section["gene_body_coverage"].update(enabled=True, refgene_bed=str(ROOT / "references/rnaseq/genes.bed12"))
        if mode == "wgbs":
            section["bismark"].update(threads=2, parallel=1)
        if mode == "chip_cr":
            section["gene_bed"] = str(ROOT / "references/yeast/genes.bed")
            if variant == "cutrun":
                # This genuine early CUT&RUN library has 25 bp reads.
                section["fastp"]["extra_args"] = "-q 20 -l 20"
        if mode == "atacseq":
            section["peak_caller"] = variant.split("_")[-1]
            section["macs3"]["genome_size"] = "1.2e7"
        config[mode] = section
        config_path = configs / (variant + ".yaml")
        roles = [{"role": "config", "path": str(config_path)}]
        for key in ("ref_genome", "transcriptome_fasta", "gene_bed"):
            if section.get(key):
                roles.append({"role": key, "path": section[key]})
        if mode == "rnaseq" and section["gene_body_coverage"]["enabled"]:
            roles.append({"role": "refgene_bed", "path": section["gene_body_coverage"]["refgene_bed"]})
        for sample, info in section["samples_info"].items():
            for run, reads in info.get("runs", {"run1": info}).items():
                for mate in ("R1", "R2"):
                    if mate in reads:
                        roles.append({"role": f"{sample}/{run}/{mate}", "path": reads[mate]})
        config["replay_evidence"] = {"roles": roles}
        config_path.write_text(yaml.safe_dump(config, sort_keys=False))


def bed12_from_gtf():
    import re
    transcripts = {}
    for line in (ROOT / "references/rnaseq/genes.gtf").read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9 or fields[2] != "exon":
            continue
        match = re.search(r'transcript_id "([^"]+)"', fields[8])
        if match:
            key = (fields[0], match[1], fields[6])
            transcripts.setdefault(key, set()).add((int(fields[3]) - 1, int(fields[4])))
    lines = []
    for (chrom, name, strand), exons in sorted(transcripts.items()):
        blocks = sorted(exons)
        start, end = blocks[0][0], max(e for _, e in blocks)
        sizes = ",".join(str(e - s) for s, e in blocks) + ","
        offsets = ",".join(str(s - start) for s, _ in blocks) + ","
        lines.append(f"{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\t{start}\t{end}\t0\t{len(blocks)}\t{sizes}\t{offsets}\n")
    if not lines:
        raise ValueError("No transcript exons in RNA-seq GTF")
    (ROOT / "references/rnaseq/genes.bed12").write_text("".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--configs-only", action="store_true", help="Regenerate isolated configs without downloads")
    mode.add_argument("--verify-prepared", action="store_true",
                      help="Verify prepared inputs against provenance and regenerate configs without downloads")
    parser.add_argument("--variants", nargs="+", choices=VARIANTS, default=list(VARIANTS),
                        help="Prepare only the selected variants (default: all)")
    parser.add_argument("--provenance", type=Path, default=ROOT / "work" / "evidence" / "provenance.json",
                        help="Destination for source and sample checksums")
    args = parser.parse_args()
    catalog = json.loads((ROOT / "datasets.json").read_text())
    if args.verify_prepared:
        verify_prepared(catalog, args.variants, args.provenance)
        print(f"Verified cached fixture inputs: {', '.join(args.variants)}", flush=True)
    if args.configs_only or args.verify_prepared:
        make_configs(catalog, args.variants)
        return
    samples, references = fixture_selection(catalog, args.variants)
    args.provenance.parent.mkdir(parents=True, exist_ok=True)
    report = {"seed": catalog["seed"], "method": "paired reservoir sampling without replacement over every source record", "samples": [], "references": []}
    for sample in samples:
        print(f"Preparing {sample['category']}: {sample['sample']}", flush=True)
        outdir = ROOT / "fastqs" / sample["category"]
        outdir.mkdir(parents=True, exist_ok=True)
        outpaths = [outdir / (sample["sample"] + f"_R{i}.fastq.gz") for i in (1, 2)]
        if any(path.exists() for path in outpaths):
            raise FileExistsError(f"Fixture already exists: {outpaths}; move it aside before regenerating")
        with tempfile.TemporaryDirectory(prefix="hydra-fastqs-") as temporary:
            originals = [Path(temporary) / f"R{i}.fastq.gz" for i in (1, 2)]
            for index, (url, path) in enumerate(zip(sample["urls"], originals)):
                fetch(url, path)
                if "md5" in sample and digest(path, "md5") != sample["md5"][index]:
                    raise ValueError(f"Source MD5 mismatch: {url}")
            source_hashes = [verify_source(path, sample["sha256"][index]) for index, path in enumerate(originals)]
            source_bytes = [path.stat().st_size for path in originals]
            total = sample_pair(originals, sample["pairs"], catalog["seed"], outpaths)
        entry = dict(sample, source_pairs=total, source_bytes=source_bytes, source_sha256=source_hashes,
                     output_sha256=[digest(path) for path in outpaths], output_bytes=[path.stat().st_size for path in outpaths])
        report["samples"].append(entry)
        args.provenance.write_text(json.dumps(report, indent=2) + "\n")
        print(f"  retained {sample['pairs']:,}/{total:,} pairs; temporary originals deleted", flush=True)
    for reference in references:
        path = ROOT / "references" / reference["path"]
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="hydra-reference-") as temporary:
            original = Path(temporary) / "reference"
            fetch(reference["url"], original)
            source_hash = verify_source(original, reference["sha256"])
            if reference["url"].endswith(".gz"):
                import shutil
                with gzip.open(original, "rb") as src, path.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
            else:
                path.write_bytes(original.read_bytes())
        report["references"].append(dict(reference, source_sha256=source_hash, output_sha256=digest(path)))
    if "rnaseq" in args.variants:
        bed12_from_gtf()
    if "atacseq_macs3" in args.variants:
        report["atac_split_runs"] = split_atac_runs(catalog)
    report["prepared_sha256"] = prepared_checksums(catalog, args.variants)
    args.provenance.write_text(json.dumps(report, indent=2) + "\n")
    make_configs(catalog, args.variants)
    print(f"Ready: {', '.join(args.variants)}; provenance: {args.provenance}", flush=True)


if __name__ == "__main__":
    main()
