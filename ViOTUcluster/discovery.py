"""Shared viral discovery: native Python CPU/GPU branches through CheckV."""
import argparse
import csv
import hashlib
import importlib.util
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import sys
import time

from Bio import SeqIO

from .CrossValid import select_contigs
from .check_removal import filter_sequences
from .shared_genes import prepare_genes, virsorter_view, predictor_namespace, read_gene_table
from .shared_io import SequenceCache, file_digest, write_json as _json_write
from .shared_hmm import database_sources, prepare_library, export_virsorter_hits
from .shared_tools import run_viralverify
from .discovery_executor import Commands, Task, execute
from .screen_exchange import (export_screen_input, load_screen_input, launch_screen,
                              import_screen_sample, export_screen_results, identity)


FASTA_SUFFIXES = ('.fa', '.fasta', '.fna')


def _runtime_env(threads):
    env = os.environ.copy()
    source = str(Path(__file__).resolve().parent.parent)
    env['PYTHONPATH'] = source + os.pathsep + env.get('PYTHONPATH', '')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[key] = str(max(1, threads))
    env['TF_NUM_INTRAOP_THREADS'] = str(max(1, threads))
    env['TF_NUM_INTEROP_THREADS'] = '1'
    env['VIOTU_WORKER_THREADS'] = str(max(1, threads))
    return env


def _cpu_config(path):
    from .capsid import PATH_KEYS
    if path is None:
        return {}
    path = Path(path).resolve()
    value = json.loads(path.read_text())
    for key in PATH_KEYS:
        if value.get(key):
            target = Path(value[key]).expanduser()
            value[key] = str(target if target.is_absolute() else path.parent / target)
    return value


def _classifier_table(config):
    if config.get('viralverify_table'):
        return Path(config['viralverify_table'])
    from .viralprediction import resolve_viralverify_command
    try:
        command = resolve_viralverify_command()
        executable = shutil.which(command[0]) or command[0]
        candidates = [Path(executable).resolve().parent.parent / 'db/classifier_table_uniq.txt']
    except (ValueError, FileNotFoundError, RuntimeError):
        candidates = []
    candidates.append(Path(sys.prefix) / 'db/classifier_table_uniq.txt')
    for path in candidates:
        if path.is_file():
            return path
    raise ValueError('Configure viralverify_table: no frequency classifier was found')


def _implementation(tool):
    root = Path(__file__).parent
    paths = [root / 'shared_tools.py', root / 'native_inputs.py']
    if tool == 'virsorter2':
        paths = [root / 'virsorter_native.py'] + sorted((root / '_vendor/virsorter').glob('*.py'))
        paths.append(root / '_vendor/virsorter/default_config.json')
    return {path.name: file_digest(path) for path in paths}


def _native_step(tool, bundle, destination, native_args, signature, expected, threads, tax=None, commands=None):
    destination = Path(destination)
    marker = destination / 'shared_step.json'
    signature = dict(signature, implementation=_implementation(tool))
    # Thread allocations affect execution, not which result is reusable.
    arguments = list(map(str, native_args))
    canonical = []
    skip = False
    for value in arguments:
        if skip:
            skip = False
        elif value in ('-t', '-j'):
            skip = True
        else:
            canonical.append(value)
    signature['native_args'] = canonical
    if marker.is_file():
        previous = json.loads(marker.read_text())
        if (previous.get('status') == 'completed' and previous.get('signature') == signature
                and all((destination / path).is_file() and file_digest(destination / path) ==
                        previous.get('outputs', {}).get(path) for path in expected)):
            return previous
        old = previous.get('signature', {})
        # geNomad's annotation is independent of final cutoffs. Its explicit
        # shared annotation receipt and native per-module cache validate reuse.
        reusable_annotation = tool == 'genomad' and all(old.get(key) == signature.get(key)
            for key in ('genes', 'contigs', 'native'))
        if not reusable_annotation:
            shutil.rmtree(destination)
    elif destination.is_dir() and any(destination.iterdir()):
        raise ValueError('Refusing to replace outputs without a shared-input receipt: ' + str(destination))
    destination.mkdir(parents=True, exist_ok=True)
    result = {'tool': tool, 'signature': signature, 'status': 'running'}
    _json_write(marker, result)
    command = [sys.executable, '-m', 'ViOTUcluster.shared_tools', tool, '--genes', str(bundle)]
    if tax is not None:
        command += ['--hmm-tax', str(tax), '--runtime', str(destination)]
    command += ['--'] + arguments
    result['command'] = command
    started = time.monotonic()
    try:
        env = _runtime_env(threads)
        env['CUDA_VISIBLE_DEVICES'] = ''
        (commands or Commands()).run(command, destination / 'native.log', env)
        if not all((destination / path).is_file() for path in expected):
            raise RuntimeError(tool + ' exited without its expected results')
        result.update(status='completed', elapsed_seconds=round(time.monotonic() - started, 3),
                      outputs={path: file_digest(destination / path) for path in expected})
        _json_write(marker, result)
        return result
    except BaseException as exc:
        result.update(status='failed', error=str(exc))
        _json_write(marker, result)
        raise


def preflight(config, database, tools=('genomad', 'virsorter', 'checkv')):
    config = _cpu_config(config)
    if database is None:
        raise ValueError('This CPU stage requires --database')
    database = Path(database).resolve()
    paths = {'virsorter': Path(config.get('virsorter_db', database / 'db')),
             'genomad': Path(config.get('genomad_db', database / 'genomad_db')),
             'checkv': Path(config.get('checkv_db', database / 'checkv-db-v1.5')),
             'viralverify_hmm': Path(config.get('viralverify_hmm', database / 'ViralVerify/nbc_hmms.h3m')),
             'library': Path(config.get('shared_hmm_dir', database / 'viotucluster_shared_hmm'))}
    sources = []
    if 'virsorter' in tools:
        paths['viralverify_table'] = _classifier_table(config)
        sources = database_sources(paths['virsorter'], paths['viralverify_hmm'])
        for source in sources:
            if not Path(source['path']).is_file():
                raise ValueError('Missing HMM source: ' + source['path'])
        if not paths['viralverify_table'].is_file():
            raise ValueError('Missing viralVerify frequency table')
        for package in ('pyhmmer', 'screed', 'click', 'ruamel.yaml', 'sklearn'):
            if importlib.util.find_spec(package) is None:
                raise ValueError('Missing CPU dependency: ' + package)
    versions = {}
    for name in ('genomad', 'checkv', 'scikit-learn', 'numpy', 'pandas', 'tensorflow', 'pyhmmer'):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    signatures = {}
    for tool in tools:
        root = paths[tool]
        if not root.is_dir():
            raise ValueError('Missing {} database: {}'.format(tool, root))
        package = 'ViOTUcluster._vendor.virsorter' if tool == 'virsorter' else tool
        spec = importlib.util.find_spec(package)
        if spec is None:
            raise ValueError('Missing CPU package: ' + package)
        code_root = Path(next(iter(spec.submodule_search_locations)))
        code = {str(path.relative_to(code_root)): file_digest(path) for path in sorted(code_root.rglob('*'))
                if path.is_file() and path.suffix in ('.py', '.json', '.yaml', '.yml')}
        subdirectories = {'genomad': [], 'virsorter': ['group', 'rbs'], 'checkv': ['hmm_db', 'genome_db']}[tool]
        files = [path for path in root.iterdir() if path.is_file()]
        for directory in subdirectories:
            files.extend(path for path in (root / directory).rglob('*') if path.is_file())
        stamps = [(str(path.relative_to(root)), path.stat().st_size, path.stat().st_mtime_ns,
                   file_digest(path) if path.stat().st_size < 65536 or path.name == 'model' else None)
                  for path in sorted(files)]
        binaries = {}
        for name in ('mmseqs', 'diamond', 'hmmsearch'):
            executable = shutil.which(name)
            if executable:
                stat = Path(executable).stat()
                binaries[name] = (str(Path(executable).resolve()), stat.st_size, stat.st_mtime_ns)
        signatures[tool] = identity({'versions': versions, 'database': stamps, 'code': code, 'binaries': binaries})
    config['_native_signatures'] = signatures
    return config, paths, sources


def prepare_stage(input_path, output, min_length=2500, threads=8, export=None):
    if threads < 1 or min_length < 0:
        raise ValueError('Invalid preparation limits')
    source, output = Path(input_path).resolve(), Path(output).resolve()
    files = sorted(path for path in source.iterdir() if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES) if source.is_dir() else [source]
    if not files or any(not path.is_file() or path.suffix.lower() not in FASTA_SUFFIXES for path in files):
        raise ValueError('No FASTA samples were found')
    names = [path.stem for path in files]
    if len(set(names)) != len(names) or any(name in ('.', '..', '') for name in names):
        raise ValueError('Input samples have invalid or colliding basenames')
    filtered = output / 'FilteredSeqs'
    filtered.mkdir(parents=True, exist_ok=True)
    preparation = {'status': 'running', 'schema': 'viotucluster-prepared-v1', 'min_length': min_length, 'samples': []}
    marker = output / 'Discovery/prepared.json'
    marker.parent.mkdir(exist_ok=True)
    _json_write(marker, preparation)
    with SequenceCache(output / 'SharedGenes/sequence_cache.sqlite', predictor_namespace()) as cache:
        for fasta in files:
            target = filtered / fasta.name
            if fasta != target:
                temporary = target.with_name(target.name + '.tmp')
                with temporary.open('w') as handle:
                    SeqIO.write((record for record in SeqIO.parse(fasta, 'fasta') if len(record.seq) >= min_length), handle, 'fasta')
                os.replace(temporary, target)
            bundle = output / 'SharedGenes' / fasta.stem
            result = prepare_genes(target, bundle, sequence_cache=cache, threads=threads, allow_empty=True)
            cache.commit()
            virsorter_view(bundle, bundle / 'virsorter')
            preparation['samples'].append({'sample': fasta.stem, 'fasta': str(target.relative_to(output)),
                                           'input_sha256': file_digest(target), 'genes': result})
    preparation['status'] = 'completed'
    _json_write(marker, preparation)
    exchange = export_screen_input(output, export)
    preparation['dataset_id'] = exchange['dataset_id']
    _json_write(marker, preparation)
    if export is not None and Path(export).resolve() != output / 'ScreenInput':
        export_screen_input(output)
    return preparation


def _prepared(output):
    output = Path(output)
    value = json.loads((output / 'Discovery/prepared.json').read_text())
    if value.get('status') != 'completed':
        raise ValueError('Run --stage prepare first')
    exchange = load_screen_input(output / 'ScreenInput')
    if value.get('dataset_id') != exchange['dataset_id']:
        raise ValueError('Prepared proteins and exported S input differ')
    for sample in value['samples']:
        if file_digest(output / sample['fasta']) != sample['input_sha256']:
            raise ValueError('Prepared input was changed: ' + sample['sample'])
    return value


def _gn_args(sample, fasta, destination, database, threads, mode):
    args = ['end-to-end', '--enable-score-calibration', str(fasta), str(destination), str(database),
            '-t', str(threads), '--max-fdr', '.05', '--max-uscg', '2', '--min-plasmid-hallmarks', '1']
    if mode == 'concentration':
        args += ['--min-score', '.7', '--min-number-genes', '0', '--min-virus-marker-enrichment', '1.5',
                 '--min-plasmid-marker-enrichment', '0', '--min-plasmid-hallmarks-short-seqs', '0']
    else:
        args += ['--min-score', '.8', '--min-number-genes', '1', '--min-virus-marker-enrichment', '0',
                 '--min-plasmid-marker-enrichment', '1.5', '--min-plasmid-hallmarks-short-seqs', '1']
    return args


def _cpu_tasks(output, prepared, config, paths, library, mode, groups, threads, commands):
    tasks = []
    for sample in prepared['samples']:
        name = sample['sample']
        bundle, root, search = output / 'SharedGenes' / name, output / 'Discovery' / name, output / 'SharedHMM' / name
        fasta = output / sample['fasta']
        signature = {'genes': file_digest(bundle / 'proteins.faa'), 'contigs': sample['input_sha256']}
        if not sample['genes']['contigs']:
            def empty(cpus, root=root, name=name):
                from .shared_tools import classify_viralverify
                folder = root / 'genomad' / (name + '_summary')
                folder.mkdir(parents=True, exist_ok=True)
                (folder / (name + '_virus_summary.tsv')).write_text('seq_name\tvirus_score\tn_hallmarks\tfdr\n')
                (folder / (name + '_plasmid_summary.tsv')).write_text('seq_name\n')
                folder = root / 'virsorter2'
                folder.mkdir(exist_ok=True)
                columns = ['seqname', 'max_score', 'max_score_group'] + groups.split(',') + ['length', 'hallmark', 'viral', 'cellular']
                (folder / 'final-viral-score.tsv').write_text('\t'.join(columns) + '\n')
                (folder / 'final-viral-boundary.tsv').write_text('seqname\tseqname_new\n')
                (folder / 'final-viral-combined.fa').write_text('')
                classify_viralverify({}, [], paths['viralverify_table'], root / 'viralverify', name)
                value = {'status': 'completed', 'skipped': 'no length-qualified contigs', 'native_calls': 0}
                _json_write(root / 'empty-input.json', value)
                return value
            tasks.append(Task(name + ':genomad', empty))
            tasks += [Task(name + ':' + tool, lambda cpus: {'status': 'empty-input'}, (name + ':genomad',))
                      for tool in ('hmm', 'viralverify', 'virsorter2')]
            continue
        def genomad(cpus, name=name, bundle=bundle, root=root, fasta=fasta, signature=signature):
            destination = root / 'genomad'
            return _native_step('genomad', bundle, destination,
                _gn_args(name, fasta, destination, paths['genomad'], cpus, mode),
                dict(signature, native=config['_native_signatures']['genomad'], mode=mode),
                [name + '_summary/' + name + '_virus_summary.tsv', name + '_summary/' + name + '_plasmid_summary.tsv'], cpus,
                commands=commands)
        def hmm(cpus, bundle=bundle, root=root, search=search):
            command = [sys.executable, '-m', 'ViOTUcluster.shared_hmm', 'search', '--library', str(paths['library']),
                       '--proteins', str(bundle / 'proteins.faa'), '--output', str(search), '--threads', str(cpus)]
            env = _runtime_env(cpus)
            env['CUDA_VISIBLE_DEVICES'] = ''
            commands.run(command, search / 'search.log', env)
            search_info = json.loads((search / 'search.json').read_text())
            tax = search / 'virsorter.best.tsv'
            marker = search / 'virsorter-export.json'
            signature = {'search': search_info['signature'], 'genes': file_digest(bundle / 'genes.tsv'),
                         'implementation': file_digest(Path(__file__).with_name('shared_hmm.py'))}
            previous = json.loads(marker.read_text()) if marker.is_file() else {}
            if not (previous.get('signature') == signature and tax.is_file() and
                    previous.get('output_sha256') == file_digest(tax)):
                aliases = {row['protein_id']: '{}||rbs:common_{}'.format(row['contig_id'], row['gene_index'])
                           for row in read_gene_table(bundle)}
                export_virsorter_hits(paths['library'], search, tax, aliases)
                _json_write(marker, {'signature': signature, 'output_sha256': file_digest(tax)})
            return search_info
        def vv(cpus, name=name, bundle=bundle, root=root, search=search):
            run_viralverify(bundle, paths['library'], search, paths['viralverify_table'], root / 'viralverify', name)
            return {'status': 'completed'}
        def vs(cpus, bundle=bundle, root=root, search=search, fasta=fasta, signature=signature):
            destination = root / 'virsorter2'
            tax = search / 'virsorter.best.tsv'
            args = ['run', '-w', str(destination), '-i', str(fasta), '--include-groups', groups, '-j', str(cpus),
                    'all', '--min-score', '.5', '--min-length', '300', '--keep-original-seq', '--use-conda-off', '-d', str(paths['virsorter'])]
            return _native_step('virsorter2', bundle, destination, args, dict(signature, library=library['signature'],
                tax=file_digest(tax), groups=groups, native=config['_native_signatures']['virsorter']),
                ['final-viral-score.tsv', 'final-viral-boundary.tsv', 'final-viral-combined.fa'], cpus, tax, commands)
        tasks += [Task(name + ':genomad', genomad, cpus=threads), Task(name + ':hmm', hmm, cpus=threads),
                  Task(name + ':viralverify', vv, (name + ':hmm',)),
                  Task(name + ':virsorter2', vs, (name + ':hmm',), threads)]
    return tasks


def _evidence_files(output, sample):
    root = output / 'Discovery' / sample
    return [root / 'genomad' / (sample + '_summary') / (sample + suffix) for suffix in
            ('_virus_summary.tsv', '_plasmid_summary.tsv')] + [root / 'viralverify' / (sample + '_result_table.csv'),
            root / 'virsorter2/final-viral-score.tsv']


def _write_cpu_receipt(output, prepared, mode, groups, records):
    samples = []
    for sample in prepared['samples']:
        paths = _evidence_files(output, sample['sample'])
        samples.append({'sample': sample['sample'], 'outputs': {str(path.relative_to(output)): file_digest(path) for path in paths}})
    value = {'status': 'completed', 'dataset_id': prepared['dataset_id'], 'mode': mode,
             'groups': groups, 'samples': samples, 'tasks': records}
    _json_write(output / 'Discovery/cpu.json', value)
    return value


def _merge_sample(output, sample, screen_results, config, paths, mode, cpus, commands, manifest=None):
    name = sample['sample']
    imported = import_screen_sample(screen_results, output / 'ScreenInput', output, name, manifest=manifest)
    root, selected_root = output / 'Discovery' / name, output / 'SeprateFile' / name
    selected_root.mkdir(parents=True, exist_ok=True)
    hallmark = selected_root / 'RoughViralPrediction/esmcapsid/contig_hallmarks.tsv'
    fasta = output / sample['fasta']
    selected = select_contigs(root / 'genomad', root / 'viralverify', root / 'virsorter2', name,
                             selected_root, mode, hallmark, contig_ids={record.id for record in SeqIO.parse(fasta, 'fasta')})
    # Preserve the pre-CheckV input separately so reruns do not feed an already
    # post-filtered FASTA back into quality estimation.
    candidates = root / 'candidates.fasta'
    with candidates.open('w') as handle:
        SeqIO.write((record for record in SeqIO.parse(fasta, 'fasta') if record.id in selected), handle, 'fasta')
    final = selected_root / (name + '_filtered.fasta')
    shutil.copyfile(candidates, final)
    if selected:
        checkv = root / 'checkv'
        args = ['end_to_end', str(candidates), str(checkv), '-t', str(cpus), '-d', str(paths['checkv'])]
        signature = {'selected': file_digest(candidates), 'genes': file_digest(output / 'SharedGenes' / name / 'proteins.faa'),
                     'native': config['_native_signatures']['checkv']}
        _native_step('checkv', output / 'SharedGenes' / name, checkv, args, signature,
                     ['quality_summary.tsv'], cpus, commands=commands)
        filter_sequences(checkv / 'quality_summary.tsv', str(final), hallmark)
    return {'sample': name, 'candidates_before_checkv': len(selected),
            'retained_after_checkv': sum(1 for _ in SeqIO.parse(final, 'fasta')), 's_model_identity': imported['model_identity'],
            'final_sha256': file_digest(final)}


def _run_cpu_stage(output, database, config_path=None, mode='non-concentration', threads=8,
                  groups='dsDNAphage,ssDNA', max_cpu_jobs=2, with_screen=False):
    if mode not in ('concentration', 'non-concentration'):
        raise ValueError('Invalid sample mode')
    if with_screen:
        if config_path is None:
            raise ValueError('The all stage requires --hallmark-config')
        from .capsid import load_config
        load_config(config_path, require_c=False)
    output = Path(output).resolve()
    prepared = _prepared(output)
    tools = ('genomad', 'virsorter', 'checkv') if with_screen else ('genomad', 'virsorter')
    config, paths, sources = preflight(config_path, database, tools)
    library = prepare_library(sources, paths['library'])
    commands = Commands()
    tasks = _cpu_tasks(output, prepared, config, paths, library, mode, groups, threads, commands)
    manifest = load_screen_input(output / 'ScreenInput')
    if with_screen:
        # Only these small owned readiness receipts are removed; scores and the
        # persistent inference cache remain reusable. This prevents stale S
        # readiness after a threshold/model change in a new all-stage run.
        for sample in prepared['samples']:
            marker = output / 'ScreenResults' / (sample['sample'] + '.json')
            if marker.is_file():
                if json.loads(marker.read_text()).get('schema') != 'viotucluster-screen-result-v1':
                    raise ValueError('Unrecognized S readiness receipt: ' + str(marker))
                marker.unlink()
        screen_task = Task('esmcapsid-s', lambda cpus: launch_screen(config_path, output / 'ScreenInput', output,
                            cpus, commands.run), cpus=1, kind='gpu')
        tasks.insert(0, screen_task)
        for sample in prepared['samples']:
            name = sample['sample']
            tasks.append(Task(name + ':checkv',
                lambda cpus, sample=sample: _merge_sample(output, sample, output, config, paths, mode, cpus, commands, manifest),
                tuple(name + ':' + tool for tool in ('genomad', 'viralverify', 'virsorter2')), threads,
                ready=lambda name=name: (output / 'ScreenResults' / (name + '.json')).is_file()))
    started = time.monotonic()
    progress_file = output / 'Discovery/tasks.json'
    last_progress = [None]
    def progress(records):
        serialized = json.dumps(records, sort_keys=True)
        if serialized != last_progress[0]:
            _json_write(progress_file, {'tasks': records})
            last_progress[0] = serialized
    results, records = execute(tasks, threads, max_cpu_jobs, commands, progress)
    cpu = _write_cpu_receipt(output, prepared, mode, groups, records)
    if not with_screen:
        return cpu
    samples = [results[sample['sample'] + ':checkv'] for sample in prepared['samples']]
    if len({sample['s_model_identity'] for sample in samples}) != 1:
        raise ValueError('Samples were screened with different S models/settings')
    result = {'status': 'completed', 'scope': 'contigs through CheckV; no downstream analysis',
              'mode': mode, 'threads': threads, 'dataset_id': prepared['dataset_id'],
              'samples': samples, 'hmm_library': library, 'tasks': records,
              'elapsed_seconds': round(time.monotonic() - started, 3)}
    _json_write(output / 'Discovery/run.json', result)
    return result


def _merge_stage(output, screen_results, database, config_path=None, mode=None, threads=8, max_cpu_jobs=2):
    output = Path(output).resolve()
    prepared = _prepared(output)
    cpu = json.loads((output / 'Discovery/cpu.json').read_text())
    if cpu.get('status') != 'completed' or cpu.get('dataset_id') != prepared['dataset_id']:
        raise ValueError('Complete the CPU branch for this protein input before merging')
    mode = mode or cpu['mode']
    if mode != cpu['mode']:
        raise ValueError('Merge mode differs from the CPU classification mode')
    for sample in cpu['samples']:
        for relative, digest in sample['outputs'].items():
            if file_digest(output / relative) != digest:
                raise ValueError('CPU evidence changed after completion: ' + relative)
    config, paths, _ = preflight(config_path, database, ('checkv',))
    manifest = load_screen_input(output / 'ScreenInput')
    screen_summary = json.loads((Path(screen_results) / 'screen-results.json').read_text())
    if (screen_summary.get('schema') != 'viotucluster-screen-results-v1'
            or screen_summary.get('status') != 'completed'
            or screen_summary.get('dataset_id') != prepared['dataset_id']
            or set(screen_summary.get('samples', [])) != {sample['sample'] for sample in prepared['samples']}):
        raise ValueError('S has not completed this exact set of samples')
    # Validate every S sample before starting any CheckV or publishing a new
    # selection. Failed/partial/wrong-input exports cannot look like negatives.
    model = screen_summary.get('model_identity')
    for sample in prepared['samples']:
        receipt = import_screen_sample(screen_results, output / 'ScreenInput', output, sample['sample'], model, manifest)
        model = receipt['model_identity']
    commands = Commands()
    tasks = [Task(sample['sample'], lambda cpus, sample=sample: _merge_sample(output, sample, screen_results,
                  config, paths, mode, cpus, commands, manifest), cpus=threads) for sample in prepared['samples']]
    started = time.monotonic()
    results, records = execute(tasks, threads, max_cpu_jobs, commands)
    value = {'status': 'completed', 'mode': mode, 'threads': threads, 'dataset_id': prepared['dataset_id'],
             'scope': 'contigs through CheckV; no downstream analysis', 'samples': [results[sample['sample']] for sample in prepared['samples']],
             'tasks': records, 'elapsed_seconds': round(time.monotonic() - started, 3)}
    _json_write(output / 'Discovery/run.json', value)
    return value


def run_cpu_stage(output, database, config_path=None, mode='non-concentration', threads=8,
                  groups='dsDNAphage,ssDNA', max_cpu_jobs=2, with_screen=False):
    marker = Path(output) / 'Discovery' / ('run.json' if with_screen else 'cpu.json')
    marker.parent.mkdir(parents=True, exist_ok=True)
    _json_write(marker, {'status': 'running', 'stage': 'all' if with_screen else 'cpu'})
    try:
        return _run_cpu_stage(output, database, config_path, mode, threads, groups, max_cpu_jobs, with_screen)
    except BaseException as exc:
        _json_write(marker, {'status': 'failed', 'error': str(exc), 'stage': 'all' if with_screen else 'cpu'})
        raise


def merge_stage(output, screen_results, database, config_path=None, mode=None, threads=8, max_cpu_jobs=2):
    marker = Path(output) / 'Discovery/run.json'
    marker.parent.mkdir(parents=True, exist_ok=True)
    _json_write(marker, {'status': 'running', 'stage': 'merge'})
    try:
        return _merge_stage(output, screen_results, database, config_path, mode, threads, max_cpu_jobs)
    except BaseException as exc:
        _json_write(marker, {'status': 'failed', 'stage': 'merge', 'error': str(exc)})
        raise


def run_discovery(input_dir, output_dir, database, config_path, mode='non-concentration', threads=8,
                  groups='dsDNAphage,ssDNA', min_length=2500, max_cpu_jobs=2):
    prepare_stage(input_dir, output_dir, min_length, threads)
    return run_cpu_stage(output_dir, database, config_path, mode, threads, groups, max_cpu_jobs, with_screen=True)


def launch_discovery(config_path, input_dir, output_dir, database, mode, threads, groups,
                     min_length=2500, timeout=None):
    command = [sys.executable, '-m', 'ViOTUcluster.discovery', '--hallmark-config', str(config_path),
               '--input', str(input_dir), '--output', str(output_dir), '--database', str(database),
               '--mode', mode, '--threads', str(threads), '--groups', groups, '--min-length', str(min_length)]
    import subprocess
    log = Path(output_dir) / 'Log/Shared_Discovery.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('w') as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True, env=_runtime_env(threads), timeout=timeout)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=('all', 'prepare', 'cpu', 'screen', 'merge'), default='all')
    parser.add_argument('--input', '-i')
    parser.add_argument('--output', '-o')
    parser.add_argument('--database', '-d')
    parser.add_argument('--hallmark-config', '--config', dest='config')
    parser.add_argument('--screen-input', help='Protein-only input package on the GPU host')
    parser.add_argument('--screen-results', help='Returned S results directory for the merge stage')
    parser.add_argument('--export-screen', help='Publish a portable protein package in this directory')
    parser.add_argument('--export-results', help='Export S evidence without the GPU score cache (screen stage)')
    parser.add_argument('--mode', choices=('concentration', 'non-concentration'))
    parser.add_argument('--threads', '-t', type=int, default=8)
    parser.add_argument('--max-cpu-jobs', type=int, default=2)
    parser.add_argument('--groups', default='dsDNAphage,ssDNA')
    parser.add_argument('--min-length', type=int, default=2500)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args(argv)
    if args.threads < 1 or args.max_cpu_jobs < 1:
        parser.error('threads and max-cpu-jobs must be positive')
    if args.check:
        if args.stage == 'screen':
            from .capsid import load_config
            if not args.config:
                parser.error('screen requires --hallmark-config')
            load_config(args.config, require_c=False)
            value = {'status': 'ready', 'stage': 'screen'}
        elif args.stage == 'prepare':
            value = {'status': 'ready', 'stage': 'prepare', 'predictor': predictor_namespace()}
        else:
            tools = ('checkv',) if args.stage == 'merge' else ('genomad', 'virsorter') if args.stage == 'cpu' else ('genomad', 'virsorter', 'checkv')
            _, paths, _ = preflight(args.config, args.database, tools)
            if args.stage == 'all':
                if not args.config:
                    parser.error('all requires --hallmark-config')
                from .capsid import load_config
                load_config(args.config, require_c=False)
            value = {'status': 'ready', 'paths': {key: str(path) for key, path in paths.items()}}
    else:
        if not args.output:
            parser.error('--output is required')
        if args.stage == 'all':
            if not args.config:
                parser.error('all requires --hallmark-config')
            from .capsid import load_config
            load_config(args.config, require_c=False)
        if args.stage in ('all', 'prepare'):
            if not args.input:
                parser.error('all/prepare requires --input')
            value = prepare_stage(args.input, args.output, args.min_length, args.threads, args.export_screen)
        if args.stage in ('all', 'cpu'):
            value = run_cpu_stage(args.output, args.database, args.config, args.mode or 'non-concentration',
                                  args.threads, args.groups, args.max_cpu_jobs, args.stage == 'all')
        elif args.stage == 'screen':
            if not args.config or not args.screen_input:
                parser.error('screen requires --screen-input and --hallmark-config')
            value = launch_screen(args.config, args.screen_input, args.output, args.threads)
            if args.export_results:
                export_screen_results(args.output, args.export_results)
        elif args.stage == 'merge':
            if not args.screen_results:
                parser.error('merge requires --screen-results')
            value = merge_stage(args.output, args.screen_results, args.database, args.config, args.mode,
                                 args.threads, args.max_cpu_jobs)
    print(json.dumps(value, indent=2))


if __name__ == '__main__':
    main()
