from ViOTUcluster.native_inputs import SharedProteins


def test_missing_rbs_is_serialized_as_the_native_none_category(tmp_path):
    # The shared TSV represents a Python None as an empty cell. geNomad's
    # native FAA reader emits the literal None category used by its RBS table.
    (tmp_path / 'genes.tsv').write_text('protein_id\tcontig_id\tgene_index\tstart\tend\tstrand\trbs_motif\tgenetic_code\tgc_cont\n'
        'a_1\ta\t1\t2\t100\t1\t\t11\t0.5\n'
        'a_2\ta\t2\t102\t200\t-1\tAGGA\t11\t0.4\n')
    rows = list(SharedProteins(tmp_path).proteins())
    assert rows[0] == ('a', '1', 2, 100, 1, 'None', 11, .5)
    assert rows[1][5] == 'AGGA'
