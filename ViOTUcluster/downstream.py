"""Continue a completed discovery: vOTUs, parallel CPU analysis and portable C."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import signal
import sys
import time

from .discovery_executor import Commands, Task, execute
from .shared_io import file_digest, write_json
from .downstream_state import table, write_table


def launch_characterization(config_path, inputs, output, threads, commands):
    config = json.loads(Path(config_path).read_text())
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent) + os.pathsep + env.get("PYTHONPATH", "")
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[key] = str(threads)
    command = [config.get("python", sys.executable), "-m", "ViOTUcluster.capsid_exchange", "--config", str(Path(config_path).resolve()),
               "--input", str(Path(inputs).resolve()), "--output", str(Path(output).resolve())]
    commands.run(command, Path(output).parent / "capsid.log", env)
    value = json.loads((Path(output) / "capsid-results.json").read_text())
    if value.get("status") != "completed":
        raise ValueError("C branch did not publish complete results")
    return value


def finalize(root, capsid_results=None, require_capsid=True):
    import pandas as pd
    from .downstream_catalog import load_catalog
    from .capsid_exchange import import_capsid_results
    root = Path(root).resolve()
    catalog = load_catalog(root)
    cpu = json.loads((root / "Downstream/cpu.json").read_text())
    if cpu.get("schema") != "viotucluster-downstream-cpu-v1" or cpu.get("status") != "completed" or cpu.get("catalog_id") != catalog["catalog_id"]:
        raise ValueError("Complete CPU analysis for this final vOTU catalog before merging")
    for relative, digest in cpu["outputs"].items():
        if file_digest(root / relative) != digest:
            raise ValueError("Final CPU output changed after completion: " + relative)
    if require_capsid and capsid_results is None:
        raise ValueError("C results are required; supply --capsid-results or explicitly use --without-capsid")
    c_result = None
    if capsid_results is not None:
        c_result = import_capsid_results(root / "CapsidInput", capsid_results, root / "Summary/Capsid")
    contigs = pd.read_csv(root / "Downstream/Genes/contigs.tsv", sep="\t", index_col="contig_id")
    ids = contigs.index.tolist()
    abundance = pd.read_csv(root / "Summary/vOTU/vOTU.Abundance.csv", index_col=0)
    taxonomy = pd.read_csv(root / "Summary/vOTU/vOTU.Taxonomy.csv", sep="\t", index_col="OTU", keep_default_na=False)
    quality = pd.read_csv(root / "Summary/vOTU/vOTU_CheckRes/quality_summary.tsv", sep="\t", index_col="contig_id", keep_default_na=False)
    for name, frame in (("abundance", abundance), ("taxonomy", taxonomy), ("quality", quality)):
        if not frame.index.is_unique or set(frame.index) != set(ids):
            raise ValueError("Final {} does not cover the exact vOTU IDs".format(name))
    metadata = contigs.join(quality.add_prefix("checkv_")).join(taxonomy)
    if c_result:
        capsid = pd.read_csv(root / "Summary/Capsid/votu_capsid_summary.tsv", sep="\t", index_col="votu_id", keep_default_na=False)
        if not capsid.index.is_unique or set(capsid.index) != set(ids):
            raise ValueError("C summary has an inconsistent vOTU set")
        metadata = metadata.join(capsid)
        joined = capsid.join(abundance)
        joined.index.name = "votu_id"
        joined.to_csv(root / "Summary/Capsid/votu_capsid_abundance.csv")
        representatives = {row["votu_id"]: row for row in table(root / "Summary/vOTU/vOTU_members.tsv") if row["representative"] == "1"}
        sources = []
        for protein in table(root / "Summary/Capsid/capsid_predictions.tsv"):
            if protein["capsid_pred"] == "1":
                sources.append(dict(representatives[protein["votu_id"]], protein_id=protein["protein_id"], internal_id=protein["internal_id"],
                                    gene_start=protein["gene_start"], gene_end=protein["gene_end"], gene_strand=protein["gene_strand"]))
        write_table(root / "Summary/Capsid/capsid_sources.tsv", sources,
                    ["internal_id", "protein_id", "votu_id", "source_sample", "source_contig", "source_kind", "gene_start", "gene_end", "gene_strand"])
    metadata.index.name = "votu_id"
    metadata.to_csv(root / "Summary/vOTU/vOTU_Metadata.tsv", sep="\t")
    value = {"schema": "viotucluster-downstream-v1", "status": "completed", "catalog_id": catalog["catalog_id"],
             "samples": catalog["samples"], "votu_count": len(ids), "capsid_completed": bool(c_result),
             "c_model_identity": c_result["c_model_identity"] if c_result else None,
             "outputs": {"metadata": "Summary/vOTU/vOTU_Metadata.tsv", "abundance": "Summary/vOTU/vOTU.Abundance.csv",
                         "taxonomy": "Summary/vOTU/vOTU.Taxonomy.csv", "quality": "Summary/vOTU/vOTU_CheckRes/quality_summary.tsv",
                         "members": "Summary/vOTU/vOTU_members.tsv"}}
    value["output_sha256"] = {name: file_digest(root / relative) for name, relative in value["outputs"].items()}
    if c_result:
        value["outputs"].update(capsid="Summary/Capsid/capsid-results.json", capsid_abundance="Summary/Capsid/votu_capsid_abundance.csv",
                                capsid_sources="Summary/Capsid/capsid_sources.tsv")
        value["output_sha256"].update({name: file_digest(root / value["outputs"][name]) for name in ("capsid", "capsid_abundance", "capsid_sources")})
    write_json(root / "Downstream/run.json", value)
    return value


def run_downstream(root, database, raw, config_path=None, capsid_config=None, threads=8, max_cpu_jobs=2,
                   disable_binning=False, reassemble=False, min_length=None, stage="all", export_capsid=None, save_intermediate=False):
    from .downstream_catalog import build_catalog
    from .downstream_cpu import cpu_tasks, finish_cpu
    from .capsid_exchange import prepare_capsid_input
    root = Path(root).resolve()
    folder = root / "Downstream"
    folder.mkdir(exist_ok=True)
    marker = folder / "run.json"
    write_json(marker, {"status": "running", "stage": stage})
    try:
        if stage in ("all", "catalog"):
            build_catalog(root, raw, disable_binning, reassemble, threads, max_cpu_jobs, min_length, save_intermediate)
            inputs = prepare_capsid_input(root)
            if export_capsid:
                prepare_capsid_input(root, export_capsid)
            if stage == "catalog":
                value = {"status": "completed", "stage": stage, "catalog_id": inputs["catalog_id"], "capsid_input_id": inputs["input_id"]}
                write_json(folder / "catalog-stage.json", value)
                write_json(marker, dict(value, status="awaiting_cpu_and_capsid"))
                return value
        if raw is None:
            raise ValueError("CPU abundance analysis requires --raw-reads")
        commands = Commands()
        catalog, tasks = cpu_tasks(root, database, raw, config_path, threads, commands)
        if stage == "all" and capsid_config:
            tasks.insert(0, Task("esmcapsid-c", lambda cpus: launch_characterization(capsid_config, root / "CapsidInput", root / "Downstream/CapsidRuntime", cpus, commands),
                                 cpus=1, kind="gpu"))
        write_json(folder / "cpu.json", {"status": "running", "catalog_id": catalog["catalog_id"]})
        def progress(records):
            write_json(folder / "tasks.json", {"tasks": records})
        results, records = execute(tasks, threads, max_cpu_jobs, commands, progress)
        cpu = finish_cpu(root, catalog, records)
        if stage == "cpu":
            write_json(marker, {"status": "awaiting_merge", "stage": stage, "catalog_id": catalog["catalog_id"]})
            return cpu
        return finalize(root, root / "Downstream/CapsidRuntime" if capsid_config else None, bool(capsid_config))
    except BaseException as exc:
        write_json(marker, {"status": "failed", "stage": stage, "error": str(exc)})
        if stage in ("all", "cpu"):
            write_json(folder / "cpu.json", {"status": "failed", "error": str(exc)})
        raise


def launch_downstream(config_path, viotu_output, database, raw, threads=8, max_cpu_jobs=2,
                      disable_binning=False, reassemble=False, min_length=None, capsid_config=None, timeout=None, save_intermediate=False):
    command = [sys.executable, "-m", "ViOTUcluster.downstream", "--stage", "all", "--output", str(Path(viotu_output).resolve()),
               "--database", str(Path(database).resolve()), "--raw-reads", str(Path(raw).resolve()),
               "--threads", str(threads), "--max-cpu-jobs", str(max_cpu_jobs)]
    if config_path:
        command += ["--config", str(Path(config_path).resolve())]
    if capsid_config:
        command += ["--capsid-config", str(Path(capsid_config).resolve())]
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
    log = Path(viotu_output) / "Log/Downstream.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        process = subprocess.Popen(command, stdout=handle, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        try:
            code = process.wait(timeout=timeout)
            if code:
                raise subprocess.CalledProcessError(code, command)
        except subprocess.TimeoutExpired:
            from .pipeline import _descendant_pids, _signal_pids, _pid_exists
            descendants = _descendant_pids(process.pid)
            _signal_pids(descendants + [process.pid], signal.SIGTERM)
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                pass
            _signal_pids([pid for pid in descendants + [process.pid] if _pid_exists(pid)], signal.SIGKILL)
            process.wait()
            raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("all", "catalog", "cpu", "capsid", "merge"), default="all")
    parser.add_argument("--output", type=Path, required=True, help="Existing discovery directory; C run directory for --stage capsid")
    parser.add_argument("--database", type=Path)
    parser.add_argument("--raw-reads", type=Path)
    parser.add_argument("--config", type=Path, help="CPU tools/database JSON configuration")
    parser.add_argument("--capsid-config", type=Path, help="GPU S/C configuration; S assets are optional for completely scored inputs")
    parser.add_argument("--capsid-input", type=Path)
    parser.add_argument("--capsid-results", type=Path)
    parser.add_argument("--export-capsid", type=Path)
    parser.add_argument("--export-results", type=Path)
    parser.add_argument("--without-capsid", action="store_true", help="Explicitly finalize CPU results without waiting for C")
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
        if args.stage == "capsid":
            if args.capsid_input is None or args.capsid_config is None:
                parser.error("--stage capsid requires --capsid-input and --capsid-config")
            from .capsid_exchange import run_capsid_input, export_capsid_results
            value = run_capsid_input(args.capsid_config, args.capsid_input, args.output)
            if args.export_results:
                export_capsid_results(args.output, args.export_results)
        elif args.stage == "merge":
            if args.without_capsid and args.capsid_results:
                raise ValueError("--without-capsid cannot be combined with --capsid-results")
            args.output.joinpath("Downstream").mkdir(exist_ok=True)
            marker = args.output / "Downstream/run.json"
            write_json(marker, {"status": "running", "stage": "merge"})
            try:
                value = finalize(args.output, args.capsid_results, not args.without_capsid)
            except BaseException as exc:
                write_json(marker, {"status": "failed", "stage": "merge", "error": str(exc)})
                raise
        else:
            if args.stage in ("all", "cpu") and (args.database is None or args.raw_reads is None):
                parser.error("CPU stages require --database and --raw-reads")
            if args.stage == "all" and args.without_capsid and args.capsid_config:
                raise ValueError("--without-capsid cannot be combined with --capsid-config")
            value = run_downstream(args.output, args.database, args.raw_reads, args.config, args.capsid_config,
                                   args.threads, args.max_cpu_jobs, args.disable_binning, args.reassemble, args.min_length,
                                   args.stage, args.export_capsid, args.save_sambamba_intermediate)
        print(json.dumps(value, indent=2))
        return 0
    except Exception as exc:
        print("ViOTUcluster downstream failed: " + str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
