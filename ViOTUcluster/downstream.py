"""Continue three-tool discoveries into vOTUs and parallel CPU profiling."""
import argparse
import json
import os
from pathlib import Path
import sys

from .discovery_executor import Commands, execute, run_logged
from .shared_io import file_digest, write_json


def finalize(root):
    import pandas as pd
    from .downstream_catalog import load_catalog
    root = Path(root).resolve()
    catalog = load_catalog(root)
    cpu = json.loads((root / "Downstream/cpu.json").read_text())
    if cpu.get("schema") != "viotucluster-downstream-cpu-v1" or cpu.get("status") != "completed" or cpu.get("catalog_id") != catalog["catalog_id"]:
        raise ValueError("Complete CPU analysis for this final vOTU catalog before merging")
    for relative, digest in cpu["outputs"].items():
        if file_digest(root / relative) != digest:
            raise ValueError("Final CPU output changed after completion: " + relative)
    contigs = pd.read_csv(root / "Downstream/Genes/contigs.tsv", sep="\t", index_col="contig_id")
    ids = contigs.index.tolist()
    abundance = pd.read_csv(root / "Summary/vOTU/vOTU.Abundance.csv", index_col=0)
    taxonomy = pd.read_csv(root / "Summary/vOTU/vOTU.Taxonomy.csv", sep="\t", index_col="OTU", keep_default_na=False)
    quality = pd.read_csv(root / "Summary/vOTU/vOTU_CheckRes/quality_summary.tsv", sep="\t", index_col="contig_id", keep_default_na=False)
    for name, frame in (("abundance", abundance), ("taxonomy", taxonomy), ("quality", quality)):
        if not frame.index.is_unique or set(frame.index) != set(ids):
            raise ValueError("Final {} does not cover the exact vOTU IDs".format(name))
    metadata = contigs.join(quality.add_prefix("checkv_")).join(taxonomy)
    metadata.index.name = "votu_id"
    metadata.to_csv(root / "Summary/vOTU/vOTU_Metadata.tsv", sep="\t")
    value = {"schema": "viotucluster-downstream-v1", "status": "completed", "catalog_id": catalog["catalog_id"],
             "samples": catalog["samples"], "votu_count": len(ids),
             "outputs": {"metadata": "Summary/vOTU/vOTU_Metadata.tsv", "abundance": "Summary/vOTU/vOTU.Abundance.csv",
                         "taxonomy": "Summary/vOTU/vOTU.Taxonomy.csv", "quality": "Summary/vOTU/vOTU_CheckRes/quality_summary.tsv",
                         "members": "Summary/vOTU/vOTU_members.tsv"}}
    value["output_sha256"] = {name: file_digest(root / relative) for name, relative in value["outputs"].items()}
    write_json(root / "Downstream/run.json", value)
    return value


def run_downstream(root, database, raw, config_path=None, threads=8, max_cpu_jobs=2,
                   disable_binning=False, reassemble=False, min_length=None, stage="all", save_intermediate=False):
    from .downstream_catalog import build_catalog
    from .downstream_cpu import cpu_tasks, finish_cpu
    root = Path(root).resolve()
    folder = root / "Downstream"
    folder.mkdir(exist_ok=True)
    marker = folder / "run.json"
    write_json(marker, {"status": "running", "stage": stage})
    try:
        if stage in ("all", "catalog"):
            catalog = build_catalog(root, raw, disable_binning, reassemble, threads, max_cpu_jobs, min_length, save_intermediate)
            if stage == "catalog":
                value = {"status": "completed", "stage": stage, "catalog_id": catalog["catalog_id"]}
                write_json(folder / "catalog-stage.json", value)
                write_json(marker, dict(value, status="awaiting_cpu"))
                return value
        if raw is None:
            raise ValueError("CPU abundance analysis requires --raw-reads")
        commands = Commands()
        catalog, tasks = cpu_tasks(root, database, raw, config_path, threads, commands)
        write_json(folder / "cpu.json", {"status": "running", "catalog_id": catalog["catalog_id"]})
        def progress(records):
            write_json(folder / "tasks.json", {"tasks": records})
        results, records = execute(tasks, threads, max_cpu_jobs, commands, progress)
        cpu = finish_cpu(root, catalog, records)
        if stage == "cpu":
            write_json(marker, {"status": "awaiting_merge", "stage": stage, "catalog_id": catalog["catalog_id"]})
            return cpu
        return finalize(root)
    except BaseException as exc:
        write_json(marker, {"status": "failed", "stage": stage, "error": str(exc)})
        if stage in ("all", "cpu"):
            write_json(folder / "cpu.json", {"status": "failed", "error": str(exc)})
        raise


def launch_downstream(config_path, viotu_output, database, raw, threads=8, max_cpu_jobs=2,
                      disable_binning=False, reassemble=False, min_length=None, timeout=None, save_intermediate=False):
    command = [sys.executable, "-m", "ViOTUcluster.downstream", "--stage", "all", "--output", str(Path(viotu_output).resolve()),
               "--database", str(Path(database).resolve()), "--raw-reads", str(Path(raw).resolve()),
               "--threads", str(threads), "--max-cpu-jobs", str(max_cpu_jobs)]
    if config_path:
        command += ["--config", str(Path(config_path).resolve())]
    if disable_binning:
        command.append("--disable-binning")
    if reassemble:
        command.append("--reassemble")
    if save_intermediate:
        command.append("--save-sambamba-intermediate")
    if min_length is not None:
        command += ["--min-length", str(min_length)]
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
    return run_logged(command, Path(viotu_output) / "Log/Downstream.log", env, timeout)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("all", "catalog", "cpu", "merge"), default="all")
    parser.add_argument("--output", type=Path, required=True, help="Existing completed discovery directory")
    parser.add_argument("--database", type=Path)
    parser.add_argument("--raw-reads", type=Path)
    parser.add_argument("--config", type=Path, help="CPU tools/database JSON configuration")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--max-cpu-jobs", type=int, default=2)
    parser.add_argument("--min-length", type=int)
    parser.add_argument("--disable-binning", action="store_true")
    parser.add_argument("--reassemble", action="store_true")
    parser.add_argument("--save-sambamba-intermediate", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.threads < 1 or args.max_cpu_jobs < 1:
            raise ValueError("CPU budgets must be positive")
        if args.stage == "merge":
            args.output.joinpath("Downstream").mkdir(exist_ok=True)
            marker = args.output / "Downstream/run.json"
            write_json(marker, {"status": "running", "stage": "merge"})
            try:
                value = finalize(args.output)
            except BaseException as exc:
                write_json(marker, {"status": "failed", "stage": "merge", "error": str(exc)})
                raise
        else:
            if args.stage in ("all", "cpu") and (args.database is None or args.raw_reads is None):
                parser.error("CPU stages require --database and --raw-reads")
            value = run_downstream(args.output, args.database, args.raw_reads, args.config,
                                   args.threads, args.max_cpu_jobs, args.disable_binning, args.reassemble, args.min_length,
                                   args.stage, args.save_sambamba_intermediate)
        print(json.dumps(value, indent=2))
        return 0
    except Exception as exc:
        print("ViOTUcluster downstream failed: " + str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
