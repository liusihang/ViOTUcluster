"""CheckV 1.0.3 HMM search with one shared, unmodified target ORF multiset."""
import os
from pathlib import Path
import time

from .shared_io import write_json


SEARCH_OPTIONS = {'E': 10.0, 'seed': 42}


def search_hmms(tmp_dir, threads, db_dir):
    """Replacement for CheckV's 80 external searches, retaining its tblout API.

    CheckV still applies its own model-specific score cutoffs (at least 25
    bits), best-hit selection and region detection. TopHits.write retains the
    native HMMER table precision consumed by CheckV, including rounded scores.
    Targets are not deduplicated or split, so database-size statistics retain
    their native meaning. Query files use filename order, rather than filesystem
    enumeration order, to make CheckV's first-wins equal-score rule repeatable.
    """
    import pyhmmer
    started = time.monotonic()
    tmp_dir = Path(tmp_dir)
    proteins = tmp_dir / 'proteins.faa'
    alphabet = pyhmmer.easel.Alphabet.amino()
    if proteins.stat().st_size:
        with pyhmmer.easel.SequenceFile(str(proteins), digital=True, alphabet=alphabet) as handle:
            targets = handle.read_block()
    else:
        targets = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    sources = sorted(path for path in Path(db_dir).iterdir() if path.suffix == '.hmm')
    model_count = 0

    def queries():
        nonlocal model_count
        for path in sources:
            with pyhmmer.plan7.HMMFile(str(path)) as models:
                for model in models:
                    model_count += 1
                    yield model

    temporary = tmp_dir / 'hmmsearch.txt.tmp'
    with temporary.open('wb') as handle:
        if targets:
            for hits in pyhmmer.hmmer.hmmsearch(queries(), targets, cpus=threads, **SEARCH_OPTIONS):
                hits.write(handle, format='targets', header=False)
        handle.write(b'# [ok]\n')
    os.replace(temporary, tmp_dir / 'hmmsearch.txt')
    result = {'backend': 'pyhmmer', 'pyhmmer': pyhmmer.__version__,
              'options': SEARCH_OPTIONS, 'threads': threads, 'target_orfs': len(targets),
              'target_deduplication': False, 'models': model_count,
              'query_files': [path.name for path in sources],
              'elapsed_seconds': round(time.monotonic() - started, 3)}
    write_json(tmp_dir / 'hmmsearch_pyhmmer.json', result)
    return result
