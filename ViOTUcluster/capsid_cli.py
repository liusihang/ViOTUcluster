"""Run capsid analysis independently or after the ViOTUcluster summary stage."""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def main(argv=None):
    parser = argparse.ArgumentParser(description="ViOTUcluster capsid analysis: S screening, ESM2 MLM+LoRA C, assembly properties")
    parser.add_argument("--config", type=Path, required=True, help="Local model/runtime JSON configuration")
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("--proteins", type=Path, help="Existing protein FASTA")
    sources.add_argument("--votu-fasta", type=Path, help="vOTU nucleotide FASTA; run Prodigal first")
    sources.add_argument("--viotu-output", type=Path, help="Existing ViOTUcluster result directory")
    sources.add_argument("--capsid-input", type=Path, help="Portable final-vOTU proteins and existing S evidence; no DNA needed")
    parser.add_argument("--output", type=Path, help="New output directory; defaults to Summary/Capsid for --viotu-output")
    parser.add_argument("--check", action="store_true", help="Check local model/head paths without loading models")
    parser.add_argument("--export-results", type=Path, help="Publish portable C results without the inference cache")
    args = parser.parse_args(argv)
    try:
        from ViOTUcluster.capsid import load_config, run_capsid
        if args.check:
            require_s = True
            if args.capsid_input:
                from ViOTUcluster.capsid_exchange import load_capsid_input
                require_s = bool(load_capsid_input(args.capsid_input)["missing_score_proteins"])
            config = load_config(args.config, require_s=require_s)
            print(json.dumps({"status": "ready", "c_model": config["c_model"], "c_adapter": config["c_adapter"]}))
            return 0
        if args.capsid_input:
            if args.output is None:
                parser.error("--capsid-input requires --output")
            from ViOTUcluster.capsid_exchange import run_capsid_input, export_capsid_results
            result = run_capsid_input(args.config, args.capsid_input, args.output)
            if args.export_results:
                export_capsid_results(args.output, args.export_results)
            print(json.dumps(result, indent=2))
            return 0
        votu_fasta = args.votu_fasta
        output = args.output
        if args.viotu_output:
            votu_fasta = args.viotu_output / "Summary" / "vOTU" / "vOTU.fasta"
            output = output or args.viotu_output / "Summary" / "Capsid"
        if not (args.proteins or votu_fasta) or output is None:
            parser.error("provide --proteins or --votu-fasta and --output, or --viotu-output")
        if not (args.proteins or votu_fasta).is_file():
            raise ValueError(f"Input does not exist: {args.proteins or votu_fasta}")
        summary = run_capsid(args.config, output, proteins=args.proteins, votu_fasta=votu_fasta,
                             viotu_output=args.viotu_output)
        print(json.dumps(summary, indent=2))
        return 0
    except Exception as exc:
        print(f"ViOTUcluster capsid analysis failed: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
