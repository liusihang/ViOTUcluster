import csv
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio import SeqIO

pyhmmer = pytest.importorskip("pyhmmer")
pytest.importorskip("pyrodigal_gv")

from ViOTUcluster.shared_genes import prepare_genes, read_gene_table, subset_proteins, virsorter_view
from ViOTUcluster.shared_hmm import (prepare_library, search_library, source_hits, model_digest,
                                   export_virsorter_hits, viralverify_features, SEARCH_OPTIONS)
from ViOTUcluster.shared_tools import classify_viralverify
from ViOTUcluster.shared_io import SequenceCache, link_input
from ViOTUcluster.shared_genes import predictor_namespace


PROTEIN = "MKKLAVLVASLAVATATATASQADKTFGQLVTADQLAAGADVVVVSTSKVGGGQIVSTKLDNAGQVTITKVDGKDTVTVE"


def make_model(sequence, name):
    alphabet = pyhmmer.easel.Alphabet.amino()
    target = pyhmmer.easel.TextSequence(name=name.encode(), sequence=sequence).digitize(alphabet)
    return pyhmmer.plan7.Builder(alphabet, seed=42).build(target, pyhmmer.plan7.Background(alphabet))[0]


def library_fixture(root):
    a = make_model(PROTEIN, "shared_A")
    alias = a.copy()
    alias.name = b"renamed_A"
    distinct = make_model(PROTEIN[::-1], "shared_A")
    sources = []
    for index, (tool, category, models) in enumerate([
            ("virsorter2", "vir", [a]), ("virsorter2", "bac", [alias]),
            ("viralverify", "nbc", [a, alias, distinct])]):
        path = root / (str(index) + ".hmm")
        with path.open("wb") as handle:
            for model in models:
                model.write(handle, binary=True)
        sources.append({"tool": tool, "category": category, "path": str(path)})
    proteins = root / "proteins.faa"
    proteins.write_text(">NODE_1_extra_1\n" + PROTEIN + "\n>NODE_1_extra_2\n" + PROTEIN +
                        "\n>NODE_2_1\n" + PROTEIN[::-1] + "\n")
    return sources, proteins


def test_joint_search_matches_each_native_source_with_original_orf_multiset(tmp_path):
    sources, proteins = library_fixture(tmp_path)
    library, search = tmp_path / "library", tmp_path / "search"
    result = prepare_library(sources, library)
    assert result["source_models"] == 5 and result["unique_models"] == 2
    assert result["duplicate_models_avoided"] == 3
    summary = search_library(library, proteins, search, threads=2)
    assert summary["target_orfs"] == 3 and not summary["target_deduplication"]
    with pyhmmer.easel.SequenceFile(str(proteins), digital=True) as handle:
        targets = handle.read_block()
    for tool in ["virsorter2", "viralverify"]:
        expected = []
        for source in sources:
            if source["tool"] != tool:
                continue
            with pyhmmer.plan7.HMMFile(source["path"]) as queries:
                # Exactly the active fork's native invocation, including defaults.
                for hits in pyhmmer.hmmer.hmmsearch(queries, targets, cpus=1, E=1e-10, T=30):
                    for hit in hits:
                        expected.append((hits.query_name.decode(), hit.name.decode(), hit.score,
                                         hit.evalue, int(hit.included), hits.Z, hits.domZ))
        restored = list(source_hits(library, search, tool))
        assert len(restored) == len(expected)
        for row, native in zip(restored, expected):
            assert (row["hmm_id"], row["protein_id"], int(row["included"])) == (native[0], native[1], native[4])
            assert float(row["score"]) == pytest.approx(native[2], abs=1e-8)
            assert float(row["evalue"]) == pytest.approx(native[3], rel=1e-8)
            assert float(row["Z"]) == native[5] == 3
            assert float(row["domZ"]) == native[6]
            assert json.loads(row["domains"])
    best = export_virsorter_hits(library, search, tmp_path / "vs.tsv")
    assert best["NODE_1_extra_1"]["category"] == "vir"  # equal score: native first source wins
    features = viralverify_features(library, search, {"NODE_1_extra_1": "NODE_1_extra",
        "NODE_1_extra_2": "NODE_1_extra", "NODE_2_1": "NODE_2"})
    assert features["NODE_1_extra"].count("shared_A") == 2
    assert features["NODE_1_extra"].count("renamed_A") == 2


def test_model_deduplication_ignores_names_but_retains_parameters_cutoffs_and_source_offsets(tmp_path):
    a = make_model(PROTEIN, "A")
    renamed = a.copy()
    renamed.name = b"other_name"
    renamed.description = b"different description"
    assert model_digest(a) == model_digest(renamed)
    renamed.cutoffs.noise = (23., 24.)
    assert model_digest(a) != model_digest(renamed)
    path = tmp_path / "twice.hmm"
    with path.open("wb") as handle:
        a.write(handle, binary=True)
        a.write(handle, binary=True)
    with pyhmmer.plan7.HMMFile(str(path)) as handle:
        first, second = list(handle)
    assert model_digest(first) == model_digest(second)


def test_viralverify_keeps_repeated_and_unknown_tokens_and_long_contig_policy(tmp_path):
    table = tmp_path / "freq.txt"
    table.write_text("capsid 1 1 1 .01 .01 .8 .0001\n")
    contigs = [{"contig_id": name, "length_bp": length, "terminal_repeat_bp": 0}
               for name, length in [("long_name_with_underscores", 4000), ("short", 2500), ("unknown", 2500)]]
    rows = classify_viralverify({"long_name_with_underscores": ["capsid", "capsid"],
                               "unknown": ["X", "Y", "Z"]}, contigs, table, tmp_path / "vv", "sample")
    assert rows[0][1] == "Virus" and rows[0][5] == "capsid capsid"
    assert rows[1][1] == "Uncertain - too short"
    assert rows[2][1] == "Uncertain - viral or bacterial"


def test_shared_gene_predictions_preserve_aliases_and_checkv_subset_coordinates(tmp_path):
    sequence = "ATG" + "GCC" * 1000 + "TAA"
    fasta = tmp_path / "sample.fasta"
    fasta.write_text(">NODE_1_extra\n" + sequence + "\n>NODE_2\n" + sequence + "\n")
    bundle = tmp_path / "bundle"
    summary = prepare_genes(fasta, bundle)
    assert summary["contigs"] == 2 and summary["unique_contigs_predicted"] == 1
    genes = read_gene_table(bundle)
    assert {row["contig_id"] for row in genes} == {"NODE_1_extra", "NODE_2"}
    assert all(1 <= int(row["start"]) <= int(row["end"]) <= len(sequence) for row in genes)
    subset = tmp_path / "subset.fasta"
    subset.write_text(">NODE_1_extra\n" + sequence + "\n")
    subset_proteins(bundle, subset, tmp_path / "selected.faa")
    assert all(record.id.startswith("NODE_1_extra_") for record in SeqIO.parse(tmp_path / "selected.faa", "fasta"))
    subset.write_text(">NODE_1_extra\nATGC\n")
    with pytest.raises(ValueError, match="coordinate reference"):
        subset_proteins(bundle, subset, tmp_path / "bad.faa")
    aliases = virsorter_view(bundle, bundle / "virsorter")
    assert all("||rbs:common_" in alias for alias in aliases.values())
    assert "seqhdr=\"NODE_1_extra||rbs:common\"" in (bundle / "virsorter/genes.gff").read_text()
    view = list(SeqIO.parse(bundle / "virsorter/contigs.fna", "fasta"))
    assert all(record.description.split()[1] == "linear" for record in view)
    assert [str(record.seq) for record in view] == [sequence, sequence]
    before = {path.name: path.stat().st_mtime_ns for path in (bundle / 'virsorter').iterdir()}
    assert virsorter_view(bundle, bundle / 'virsorter') == aliases
    assert before == {path.name: path.stat().st_mtime_ns for path in (bundle / 'virsorter').iterdir()}


def test_changed_hmm_source_or_target_invalidates_reuse(tmp_path):
    sources, proteins = library_fixture(tmp_path)
    library, search = tmp_path / "db", tmp_path / "run"
    old = prepare_library(sources, library)
    before = search_library(library, proteins, search)
    proteins.write_text(proteins.read_text() + ">extra\n" + PROTEIN + "\n")
    after = search_library(library, proteins, search)
    assert before["signature"] != after["signature"] and after["target_orfs"] == 4
    changed = make_model(PROTEIN, "new")
    with Path(sources[0]["path"]).open("ab") as handle:
        changed.write(handle, binary=True)
    assert prepare_library(sources, library)["signature"] != old["signature"]


def test_persistent_gene_cache_restores_new_sample_ids_without_predicting_again(tmp_path):
    sequence = "ATG" + "GCC" * 1000 + "TAA"
    first = tmp_path / "first.fasta"
    second = tmp_path / "second.fasta"
    first.write_text(">old_name\n" + sequence + "\n")
    second.write_text(">new_name_with_underscores\n" + sequence + "\n")
    path = tmp_path / "cache.sqlite"
    with SequenceCache(path, predictor_namespace()) as cache:
        assert prepare_genes(first, tmp_path / "first", cache)["unique_contigs_predicted"] == 1
    with SequenceCache(path, predictor_namespace()) as cache:
        result = prepare_genes(second, tmp_path / "second", cache)
        assert result["unique_contigs_predicted"] == 0
    genes = read_gene_table(tmp_path / "second")
    assert genes and all(row["contig_id"] == "new_name_with_underscores" for row in genes)
    assert (tmp_path / "second/contigs.fna").samefile(second)
    shared = tmp_path / "view.fna"
    link_input(second, shared)
    assert shared.samefile(second)
    # Replacing a published view cannot mutate the old linked input.
    link_input(first, shared)
    assert shared.samefile(first) and second.read_text().startswith(">new_name")


def test_parallel_prediction_matches_serial_and_empty_filtered_samples_are_valid(tmp_path):
    fasta = tmp_path / 'sample.fasta'
    sequence = 'ATG' + 'GCC' * 1000 + 'TAA'
    fasta.write_text('>one\n' + sequence + '\n>two\n' + sequence + '\n>three\n' + sequence[::-1] + '\n')
    one, many = tmp_path / 'one', tmp_path / 'many'
    serial = prepare_genes(fasta, one, threads=1)
    parallel = prepare_genes(fasta, many, threads=3)
    assert serial['unique_contigs_predicted'] == parallel['unique_contigs_predicted'] == 2
    for name in ('proteins.faa', 'genes.gff', 'genes.tsv', 'contigs.tsv'):
        assert (one / name).read_bytes() == (many / name).read_bytes()
    fasta.write_text('')
    empty = prepare_genes(fasta, tmp_path / 'empty', threads=2, allow_empty=True)
    assert empty['orfs'] == empty['contigs'] == 0
    assert (tmp_path / 'empty/proteins.faa').read_text() == ''
