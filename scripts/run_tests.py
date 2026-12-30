#!/usr/bin/env python3
"""Run the complete local/CI test suite and verify its saved results."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from pathlib import Path
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import textwrap
import time
from typing import NamedTuple

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.9 and 3.10
    import tomli as tomllib


ROOT = Path(__file__).resolve().parents[1]


class Command(NamedTuple):
    name: str
    argv: list[str]
    cwd: Path
    label: str
    requires: tuple[str, ...] = ()


RECIPE_MANIFEST = Path('tests/recipes/recipes.toml')


def load_recipes(source, errors=None, selected_builds=None, selected_suite=None):
    source = Path(source).resolve()
    recipes = []
    try:
        with (source / RECIPE_MANIFEST).open('rb') as stream:
            manifest = tomllib.load(stream)
        if manifest.get('schema') != 1:
            raise ValueError(f'Unsupported recipe manifest schema: {manifest.get("schema")}')
    except (OSError, ValueError) as error:
        if errors is None:
            raise
        errors.append(str(error))
        return recipes
    identifiers = set()
    registered_scripts = set()
    required = {'id', 'title', 'script', 'suites', 'build', 'requires'}
    for record in manifest.get('test', []):
        if (selected_builds is not None and record.get('build') in {'standard', 'axisymmetric'}
                and record['build'] not in selected_builds):
            continue
        if selected_suite is not None and 'suites' in record and selected_suite not in record['suites']:
            continue
        try:
            missing = required - record.keys()
            if missing:
                raise ValueError(f'Recipe is missing fields: {", ".join(sorted(missing))}')
            if record['build'] not in {'standard', 'axisymmetric'}:
                raise ValueError(f'Invalid recipe geometry: {record["build"]}')
            identifier = record['id']
            if identifier in identifiers:
                raise ValueError(f'Duplicate recipe id: {identifier}')
            identifiers.add(identifier)
            script = (source / record['script']).resolve()
            if source not in script.parents or not script.is_file():
                raise ValueError(f'Missing or invalid recipe script for {identifier}: {script}')
            if script in registered_scripts:
                raise ValueError(f'Recipe script is registered more than once: {script}')
            if record.get('mms_level') not in (None, 'quick', 'qualification'):
                raise ValueError(f'Invalid MMS level: {identifier}')
            stages = record.get('stages', [])
            if len(stages) != len(set(stages)) or not set(stages) <= {'run', 'prepare', 'compare'}:
                raise ValueError(f'Invalid recipe stages for {identifier}: {stages}')
            registered_scripts.add(script)
            recipes.append({**record, 'script_path': script})
        except (OSError, ValueError, TypeError) as error:
            if errors is None:
                raise
            errors.append(str(error))
    # Extra scripts do not change the registered suite and must not block it.
    declared = {str(record.get('script', '')) for record in manifest.get('test', [])}
    unregistered = sorted(str(path.relative_to(source)) for path in
                          (source / 'tests/recipes').rglob('*.sh')
                          if str(path.relative_to(source)) not in declared)
    if unregistered:
        print('WARNING: Unregistered recipe scripts will not run: ' + ', '.join(unregistered),
              file=sys.stderr)
    return sorted(recipes, key=lambda recipe: (recipe.get('order', 1000), recipe['id']))


def execution_source(run, manifest):
    return Path(manifest['source']) if manifest.get('live_source') else run / 'source'


def select_recipe(recipes, identifier):
    matches = [recipe for recipe in recipes if recipe['id'] == identifier]
    if not matches:
        raise ValueError(f'Unknown test recipe: {identifier}')
    return matches[0]


def load_recipe_suites(source, recipes):
    source = Path(source).resolve()
    with (source / RECIPE_MANIFEST).open('rb') as stream:
        manifest = tomllib.load(stream)
    recipe_ids = {recipe['id'] for recipe in recipes}
    suite_ids = set()
    suites = []
    for record in manifest.get('suite', []):
        identifier = record.get('id')
        if not identifier or not record.get('title'):
            raise ValueError(f'Invalid recipe suite: {record}')
        if identifier in suite_ids or identifier in recipe_ids:
            raise ValueError(f'Duplicate recipe or suite id: {identifier}')
        members = [recipe['id'] for recipe in recipes if identifier in recipe['suites']]
        if not members:
            raise ValueError(f'Recipe suite has no members: {identifier}')
        suite_ids.add(identifier)
        suites.append({**record, 'recipes': members})
    return suites


def recipe_display_commands(recipe):
    sections = []
    stage = None
    lines = []
    for line in recipe['script_path'].read_text().splitlines():
        stripped = line.strip()
        if stripped.startswith('# THESEUS_SHOW '):
            if stage is not None:
                raise ValueError(f'Nested display section in {recipe["id"]}')
            stage = stripped.removeprefix('# THESEUS_SHOW ')
            lines = []
        elif stripped == '# THESEUS_SHOW_END':
            if stage is None:
                raise ValueError(f'Unmatched display section end in {recipe["id"]}')
            sections.append((stage, textwrap.dedent('\n'.join(lines)).strip()))
            stage = None
        elif stage is not None:
            lines.append(line)
    if stage is not None or not sections or any(not command for _, command in sections):
        raise ValueError(f'Invalid or missing display sections in {recipe["id"]}')
    expected = recipe.get('stages', [])
    shown = [section_stage for section_stage, _ in sections]
    if shown != expected:
        raise ValueError(f'Display stages for {recipe["id"]} are {shown}; expected {expected}')
    return sections


def print_recipe_list(recipes, recipe_suites):
    print('Recipes:')
    print(f'{"ID":24} {"BUILD":12} {"SUITES":28} TITLE')
    for recipe in recipes:
        suites = ','.join(recipe['suites'])
        print(f'{recipe["id"]:24} {recipe["build"]:12} {suites:28} {recipe["title"]}')
    if recipe_suites:
        print('\nSuites:')
        for suite in recipe_suites:
            print(f'{suite["id"]:24} {suite["title"]}')


def show_recipe(recipe):
    print(f'# {recipe["id"]}: {recipe["title"]}')
    for stage, command in recipe_display_commands(recipe):
        print(f'\n# {stage}')
        print(command)


def show_recipe_suite(suite, recipes):
    by_id = {recipe['id']: recipe for recipe in recipes}
    print(f'# {suite["id"]}: {suite["title"]}')
    for identifier in suite['recipes']:
        print()
        show_recipe(by_id[identifier])


def build_database(build, prefix=None):
    if prefix is not None:
        return str(prefix.resolve() / 'database')
    cache = build / 'CMakeCache.txt'
    if cache.is_file():
        text = cache.read_text()
        if not re.search(r'^THESEUS_WITH_PLATO:BOOL=(ON|YES|TRUE|1)$', text, re.MULTILINE | re.IGNORECASE):
            return None
        match = re.search(r'^PLATO_DB_PATH:[^=]*=(.*)$', cache.read_text(), re.MULTILINE)
        if match and match[1]:
            path = Path(match[1])
            return str(path if path.is_absolute() else (build / path).resolve())
    return None


def recipe_command(recipe, args, stage=None):
    build_option = '--build-' + recipe['build']
    build = getattr(args, 'build_' + recipe['build'])
    if build is None:
        raise ValueError(f'{recipe["id"]} requires {build_option}')
    cache = build / 'CMakeCache.txt'
    if 'plato' in recipe.get('requires', []) and cache.is_file():
        if not re.search(r'^THESEUS_WITH_PLATO:BOOL=(ON|YES|TRUE|1)$', cache.read_text(), re.MULTILINE | re.IGNORECASE):
            raise ValueError(f"{recipe['id']} requires a PLATO-enabled build and thermodynamic database")
    command = [
        'bash', str(recipe['script_path']),
        '--source', str(args.source.resolve()),
        build_option, str(build.resolve()),
        '--output', str(args.results.resolve()),
        '--device', args.device,
        '--python', str(Path(args.python).expanduser()),
        '--ranks', str(args.ranks),
    ]
    if args.prefix is not None:
        command.extend(['--prefix', str(args.prefix.resolve())])
    database = build_database(build, args.prefix)
    if database is not None:
        command.extend(['--database', database])
    if recipe.get('flux_selection'):
        command.extend(['--fluxes', getattr(args, 'fluxes', 'all')])
    if recipe.get('matrix_selection'):
        for option, default in (('cells', '12,18,27,40,60,90'), ('degrees', '1,2,3,4,5'), ('mesh_levels', 5),
                                ('start_level', 1), ('base_cells', 3),
                                ('reference_dt', .001), ('final_time', .2), ('regime', 'transonic')):
            command.extend(['--' + option.replace('_', '-'), str(getattr(args, option, default))])
    if stage is not None:
        command.extend(['--stage', stage])
    return command


def write_mpi_launcher(path, python, helper, mpiexec, mpi_args):
    path.write_text('#!/bin/bash\nexec ' + shlex.join(
        [str(python), str(helper), str(mpiexec), json.dumps(mpi_args)]) + ' "$@"\n')
    path.chmod(0o755)


def run_recipe(recipe, args, stdout=None):
    command = recipe_command(recipe, args)
    print('Recipe command: ' + shlex.join(command), flush=True)
    env = os.environ.copy()
    if not args.mpiexec:
        return subprocess.run(command, cwd=args.source.resolve(), env=env,
                              check=False, timeout=getattr(args, 'timeout', 3600), stdout=stdout,
                              stderr=subprocess.STDOUT if stdout is not None else None).returncode
    mpiexec = shutil.which(args.mpiexec)
    if not mpiexec:
        raise ValueError(f'Executable not found: {args.mpiexec}')
    with tempfile.TemporaryDirectory(prefix='theseus-mpi-launcher-') as directory:
        launcher = Path(directory) / 'theseus-mpi-launcher'
        write_mpi_launcher(launcher, Path(args.python).expanduser(),
                           args.source.resolve() / 'scripts/mpi_launcher.py',
                           mpiexec, args.mpi_arg)
        env['THESEUS_MPI_LAUNCHER'] = str(launcher)
        return subprocess.run(command, cwd=args.source.resolve(), env=env,
                              check=False, timeout=getattr(args, 'timeout', 3600), stdout=stdout,
                              stderr=subprocess.STDOUT if stdout is not None else None).returncode



def run_recipe_suite(suite, recipes, args):
    """Evaluate selected existing builds; no configure or compilation commands."""
    selected = [recipe for recipe in recipes if recipe['id'] in suite['recipes']]
    builds = {}
    for recipe in selected:
        recipe_command(recipe, args)  # Validate required arguments before creating output.
        kind = recipe['build']
        if kind in builds:
            continue
        build = getattr(args, 'build_' + kind).resolve()
        executable = build/'theseus'
        cache = build/'CMakeCache.txt'
        if not executable.is_file() or not cache.is_file():
            raise ValueError(f'Prepared build requires theseus and CMakeCache.txt: {build}')
        axis = bool(re.search(r'^AXISYMMETRIC:BOOL=(ON|YES|TRUE|1)$', cache.read_text(), re.MULTILINE | re.IGNORECASE))
        if axis != (kind == 'axisymmetric'):
            raise ValueError(f'Build geometry does not match {kind}: {build}')
        if args.device == 'cuda' and not re.search(r'^ENABLE_CUDA:BOOL=(ON|YES|TRUE|1)$', cache.read_text(), re.MULTILINE | re.IGNORECASE):
            raise ValueError(f'CUDA requested but not enabled: {build}')
        builds[kind] = dict(path=str(build), executable_sha256=digest(executable),
                            cmake_cache_sha256=digest(cache))
    output = args.results.resolve()
    if output.exists():
        raise ValueError(f'Results path already exists: {output}')
    output.mkdir(parents=True)
    for kind, identity in builds.items():
        shutil.copy2(Path(identity['path'])/'CMakeCache.txt', output/(kind + '-CMakeCache.txt'))
    checker_files = sorted(set(args.source.resolve().glob('tests/*.py'))
                           | set(args.source.resolve().glob('tests/mms/*.py'))
                           | set(args.source.resolve().glob('tests/recipes/**/*.sh'))
                           | set(args.source.resolve().glob('tests/recipes/*.bash'))
                           | set(args.source.resolve().glob('tests/recipes/recipes.toml'))
                           | set(args.source.resolve().glob('scripts/run_tests.py')))
    checker_identity = {str(p.relative_to(args.source.resolve())): digest(p) for p in checker_files}
    result = dict(suite=suite['id'], state='running', device=args.device, builds=builds,
                  fluxes=getattr(args, 'fluxes', 'all'),
                  source=str(args.source.resolve()), checker_sha256=checker_identity, steps=[],
                  scope='Selected recipes against supplied executables; not a full-suite commit gate.')
    write_json(output/'results.json', result)
    for recipe in selected:
        child = argparse.Namespace(**vars(args))
        child.results = output/recipe['id']
        started = time.monotonic()
        log = output/(recipe['id'] + '.log')
        print(f"Running {recipe['id']}; log: {log}", flush=True)
        with log.open('w') as stream:
            try:
                code = run_recipe(recipe, child, stdout=stream)
                state = 'passed' if code == 0 else 'failed'
                reason = None
            except Exception as error:
                code = None
                state = 'failed'
                reason = str(error)
                stream.write(reason + '\n')
        result['steps'].append(dict(name=recipe['id'], state=state, returncode=code,
                                    reason=reason, elapsed_seconds=time.monotonic() - started,
                                    log=log.name))
        write_json(output/'results.json', result)
    result['state'] = 'passed' if all(r['state'] == 'passed' for r in result['steps']) else 'failed'
    # A changed binary/cache invalidates this run's single-build identity.
    for kind, identity in builds.items():
        build = Path(identity['path'])
        if digest(build/'theseus') != identity['executable_sha256'] or digest(build/'CMakeCache.txt') != identity['cmake_cache_sha256']:
            result['state'] = 'failed'
            result['error'] = f'Build changed during evaluation: {kind}'
    if any(not (args.source.resolve()/name).is_file() or digest(args.source.resolve()/name) != checksum
           for name, checksum in checker_identity.items()):
        result['state'] = 'failed'
        result['error'] = 'Verification inputs changed during evaluation'
    write_json(output/'results.json', result)
    lines = [f"{suite['title']}: {result['state'].upper()}", result['scope'], '']
    lines.extend(f"{r['state'].upper():6} {r['elapsed_seconds']:.2f}s {r['name']} ({r['log']})"
                 for r in result['steps'])
    if result.get('error'):
        lines.append(result['error'])
    (output/'summary.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines), flush=True)
    return 0 if result['state'] == 'passed' else 1

def git(source, *args):
    return subprocess.check_output(['git', '-C', str(source), *args])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_files(source, excluded_results=None):
    names = git(source, 'ls-files', '-z', '--cached', '--others', '--exclude-standard')
    tracked = {os.fsdecode(n) for n in git(source, 'ls-files', '-z', '--cached').split(b'\0') if n}
    files = {}
    for name in sorted(set(os.fsdecode(n) for n in names.split(b'\0') if n)):
        path = source / name
        if excluded_results and Path(excluded_results) in Path(name).parents:
            continue
        if path.is_symlink() and name not in tracked:
            # Local working-directory links are not versioned source inputs.
            # Their in-repository targets are collected by their own paths.
            continue
        if path.is_symlink():
            raise ValueError(f'Source symlinks are not supported in snapshots: {name}')
        if not path.exists():  # A tracked deletion is represented by its absence.
            continue
        if not path.is_file():
            raise ValueError(f'Expected a source file, not a directory/submodule: {name}')
        files[name] = {'sha256': digest(path), 'executable': bool(path.stat().st_mode & 0o111)}
    return files


def documentation(name):
    path = Path(name)
    return (path.suffix in {'.md', '.dox'} and
            (len(path.parts) == 1 or path.parts[0] == 'docs' or
             (path.parts[0] == 'TestCases' and path.name == 'README.md')))


def changed_files(before, after):
    return sorted(name for name in before.keys() | after.keys()
                  if before.get(name) != after.get(name))


def write_json(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def save_results(run, results):
    write_json(run / 'results.json', results)
    lines = [f"Test suite: {results['state'].upper()}", f"Run: {run}",
             f"Suite: {results.get('suite', 'full')}; device: {results.get('device', 'cpu')}",
             f"MMS level: {results.get('mms_level', 'quick')}", '']
    if results.get('suite', 'full') == 'full' and results.get('with_plato') is not None:
        lines.append('PLATO in fresh builds: ' + results['with_plato'])
    for step in results['steps']:
        elapsed = f"{step['elapsed_seconds']:.2f} s" if 'elapsed_seconds' in step else '—'
        label = step.get('label', step['name'])
        detail = step.get('reason') or step.get('log', '')
        lines.append(f"{step['state'].upper():8} {elapsed:>10}  {label} — {detail}")
    for exclusion in results.get('excluded_checks', []):
        lines.append(f"EXCLUDED {exclusion['name']} — {exclusion['reason']}")
    if results.get('error'):
        lines.extend(['', results['error']])
    if results.get('suite', 'full') == 'full':
        lines.extend(['', 'Commit eligibility: run scripts/run_tests.py check against the current source.'])
    else:
        lines.extend(['', 'Results apply to the selected existing build(s).'])
    temporary = run / 'summary.tmp'
    temporary.write_text('\n'.join(lines) + '\n')
    temporary.replace(run / 'summary.txt')


def discover_plato(prefix):
    """Select installed LTE support; reject partial installations rather than hiding them."""
    header = prefix / 'include/plato_Cpp_library_interface.h'
    libraries = [path for directory in ('lib', 'lib64')
                 for pattern in ('libplato.a', 'libplato.so*', 'libplato*.dylib',
                                 'libPlato.a', 'libPlato.so*', 'libPlato*.dylib')
                 for path in (prefix / directory).glob(pattern) if path.is_file()]
    database = prefix / 'database'
    present = header.exists() or bool(libraries) or database.exists()
    if not present:
        return 'OFF'
    missing = []
    if not header.is_file():
        missing.append('PLATO C++ header')
    if not libraries:
        missing.append('PLATO library')
    for directory in ('thermo', 'mixture'):
        path = database / directory
        if not path.is_dir() or not any(path.iterdir()):
            missing.append('database/' + directory)
    if missing:
        raise ValueError('Incomplete PLATO installation in ' + str(prefix) + ': missing ' + ', '.join(missing))
    return 'ON'


def plato_enabled(manifest, geometry):
    """Full runs use installed dependencies; existing builds use their CMake cache."""
    if manifest.get('suite', 'full') == 'full':
        return manifest.get('with_plato', 'ON') == 'ON'
    return manifest.get('build_capabilities', {}).get(geometry, {}).get('plato', True)


def exclude_plato_check(manifest, name, geometry):
    if plato_enabled(manifest, geometry):
        return False
    exclusion = {'name': name, 'reason': 'PLATO disabled in ' + geometry + ' build'}
    exclusions = manifest.setdefault('excluded_checks', [])
    if exclusion not in exclusions:
        exclusions.append(exclusion)
    return True


def integrated_commands(run, manifest, builds):
    source = execution_source(run, manifest)
    device = manifest.get('device', 'cpu')
    entries = [
        ('cfl', 'Timestep and CFL', 'standard', 'timestep_cfl_integration_test.py',
         ['--database', str(Path(manifest.get('prefix') or '.') / 'database'), '--reference', str(builds['standard'] / 'tests/table_lookup_tests')]),
        ('lte-tgv-device', '3D LTE TGV evolution and device parity', 'standard',
         'lte_tgv_device_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]),
        ('helmholtz-lteec', 'Helmholtz LTEEC 3D evolution and device parity', 'standard',
         'lte_tgv_device_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database'),
          '--numerical-flux', 'LTEECFlux', '--mixture', 'air5']),
        ('helmholtz-pirozzoli', 'Helmholtz Pirozzoli 3D control and device parity', 'standard',
         'lte_tgv_device_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database'),
          '--gas-model', 'lte_helmholtz', '--numerical-flux', 'Pirozzoli', '--mixture', 'air5']),
        ('restart', 'Cartesian Checkpoint Restart', 'standard', 'restart_integration_test.py', []),
        ('output-schedule', 'Explicit output schedules', 'standard', 'output_schedule_integration_test.py', []),
        ('initial-state', 'Physical Initial States', 'standard', 'physical_initial_state_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]),
        ('visualization', 'Derived Visualization', 'standard', 'derived_visualization_integration_test.py',
         ['--database', str(Path(manifest.get('prefix') or '.') / 'database'), '--reference', str(builds['standard'] / 'tests/table_lookup_tests')]),
        ('axis-inviscid-sphere', 'Axisymmetric Inviscid Sphere', 'axisymmetric', 'axisymmetric_flow_over_sphere_integration_test.py', ['--case', 'inviscid']),
        ('axis-viscous-sphere', 'Axisymmetric Viscous Sphere', 'axisymmetric', 'axisymmetric_flow_over_sphere_integration_test.py', ['--case', 'viscous']),
        ('axis-restart', 'Axisymmetric Checkpoint Restart', 'axisymmetric', 'restart_integration_test.py', ['--axisymmetric']),
        ('px-chamber', 'CPG PX Chamber', 'axisymmetric', 'px_chamber_integration_test.py', []),
        ('fluid-domain', 'Shared-parent fluid domain startup', 'axisymmetric', 'fluid_domain_integration_test.py', []),
        ('sampled-initialization', 'Sampled physical initialization and restart', 'axisymmetric', 'sampled_initialization_integration_test.py', []),
        ('boundary-state', 'Physical Boundary States', 'axisymmetric', 'physical_boundary_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]),
        ('lte-px-chamber', 'LTE PX Chamber', 'axisymmetric', 'lte_px_chamber_integration_test.py', ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]),
    ]
    runtime_flux = bool(manifest.get('flux_dir')) if manifest.get('suite', 'full') == 'full' else \
        manifest.get('build_capabilities', {}).get('axisymmetric', {}).get('flux', False)
    if runtime_flux:
        flux_options = ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]
        if manifest.get('suite', 'full') == 'full' or 'standard' in manifest.get('builds', {}):
            flux_options += ['--without-flux-executable', str(builds['standard'] / 'theseus')]
        entries.append(('flux-worker-runtime', 'CPU worker runtime — exact CPU equivalence',
                        'axisymmetric', 'flux_worker_runtime_integration_test.py',
                        ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]))
        entries.append(('flux-runtime', 'LTE Flux runtime exchange', 'axisymmetric',
                        'flux_runtime_integration_test.py',
                        flux_options))
        entries.append(('px-coupling-startup', 'PX shared-domain LTE coupling startup', 'axisymmetric',
                        'px_coupling_startup_test.py',
                        ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]))
        entries.append(('flux-curved-surfaces', 'LTE Flux curved physical surfaces', 'axisymmetric',
                        'flux_curved_surfaces_integration_test.py',
                        ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]))
        entries.append(('flux-sibling-runtime', 'LTE Flux sibling-domain runtime', 'axisymmetric',
                        'flux_sibling_runtime_integration_test.py',
                        ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]))
        entries.append(('flux-restart', 'LTE Flux checkpoint restart', 'axisymmetric',
                        'flux_restart_integration_test.py',
                        ['--database', str(Path(manifest.get('prefix') or '.') / 'database')]))
    entries.extend([
        ('source-mms', 'Manufactured source evolution', 'standard', 'mms/source_mms_integration_test.py', []),
        ('euler-mms', 'Periodic CPG Euler MMS spatial convergence', 'standard',
         'mms/euler_mms_integration_test.py', []),
    ])
    commands = []
    for name, title, geometry, script, options in entries:
        if manifest.get('suite', 'full') != 'full' and geometry not in manifest.get('builds', {}):
            continue
        if '--database' in options and exclude_plato_check(manifest, 'integration-' + name, geometry):
            continue
        requirements = ('python-dependencies',)
        if manifest.get('suite', 'full') == 'full':
            requirements += ('build-' + geometry,)
        if '--without-flux-executable' in options and manifest.get('suite', 'full') == 'full':
            requirements += ('build-standard',)
        if '--database' in options:
            database = manifest.get('build_databases', {}).get(geometry)
            if database is not None:
                options = list(options)
                options[options.index('--database') + 1] = database
        # This check isolates transport/runtime changes against the CPU reference.
        # CUDA execution has separate device verification; do not imply it here.
        test_device = 'cpu' if name == 'flux-worker-runtime' else device
        command = [manifest['python'], str(source / 'tests' / script),
                   '--source', str(source), '--executable', str(builds[geometry] / 'theseus'),
                   '--device', test_device, *options]
        commands.append(Command('integration-' + name, command, run / 'integrated' / name,
                                title + ' — integration', requirements))
    return commands


def suite_recipe_commands(run, manifest, builds):
    source = execution_source(run, manifest)
    suite = manifest.get('suite', 'full')
    commands = []
    errors = []
    recipes = load_recipes(source, errors=errors,
                           selected_builds=set(manifest['builds']) if suite != 'full' else None,
                           selected_suite='integrated' if suite == 'prepared' else suite)
    for index, error in enumerate(errors):
        commands.append(Command(f'recipe-registration-{index}',
            [manifest['python'], '-c', 'import sys; print(' + repr(error) + ', file=sys.stderr); sys.exit(1)'],
            run, 'Recipe registration failure'))
    for recipe in recipes:
        if ('integrated' if suite == 'prepared' else suite) not in recipe['suites']:
            continue
        if suite != 'full' and recipe['build'] not in manifest.get('builds', {}):
            continue
        if recipe.get('mms_level') is not None and recipe['mms_level'] != manifest.get('mms_level', 'quick'):
            continue
        if 'plato' in recipe['requires'] and exclude_plato_check(manifest, 'recipe-' + recipe['id'], recipe['build']):
            continue
        arguments = argparse.Namespace(
            source=source,
            build_standard=builds['standard'],
            build_axisymmetric=builds['axisymmetric'],
            prefix=Path(manifest['prefix']) if manifest.get('prefix') else None,
            results=run / 'recipes' / recipe['id'],
            device=manifest.get('device', 'cpu'),
            python=manifest['python'],
            ranks=manifest.get('ranks', 2),
            fluxes=manifest.get('fluxes', 'all'),
            regime=manifest.get('regime', 'transonic'),
        )
        requirements = []
        if suite == 'full':
            requirements.append('build-' + recipe['build'])
        if {'python', 'pyvista'} & set(recipe['requires']):
            requirements.append('python-dependencies')
        previous = None
        stages = recipe.get('stages', [])
        if not stages:
            commands.append(Command(
                'recipe-' + recipe['id'],
                recipe_command(recipe, arguments),
                source,
                recipe['title'] + ' — recipe',
                tuple(requirements),
            ))
            continue
        stage_labels = {
            'run': 'Theseus run',
            'prepare': 'reference preparation',
            'compare': 'comparison',
        }
        for stage in stages:
            stage_requirements = list(requirements)
            if previous is not None:
                stage_requirements.append(previous)
            name = 'recipe-' + recipe['id'] + '-' + stage
            commands.append(Command(
                name,
                recipe_command(recipe, arguments, stage),
                source,
                recipe['title'] + ' — ' + stage_labels.get(stage, stage),
                tuple(stage_requirements),
            ))
            previous = name
    return commands


def suite_commands(run, manifest):
    """The full test suite shared by local runs and both CI workflows."""
    source = execution_source(run, manifest)
    python = manifest['python']
    prefix = manifest['prefix']
    full = manifest.get('suite', 'full') == 'full'
    builds = {name: Path(manifest.get('builds', {}).get(name, run / ('build-' + name)))
              for name in ('standard', 'axisymmetric')}
    commands = [Command('python-dependencies', [python, '-c',
                'import sys, pyvista; print(sys.version); print("pyvista", pyvista.__version__)'],
                run, 'Python dependencies')]
    if full:
        for name, command in [('cmake-version', ['cmake', '--version']),
                              ('compiler-c', [manifest['cc'], '--version']),
                              ('compiler-cxx', [manifest['cxx'], '--version'])]:
            commands.append(Command(name, command, run, name.replace('-', ' ').capitalize()))
        if manifest.get('mpiexec'):
            commands.append(Command('mpi-version', [manifest['mpiexec'], '--version'], run, 'MPI version'))
        for axis in (False, True):
            label = 'axisymmetric' if axis else 'standard'
            build = builds[label]
            configure = ['cmake', '-S', str(source), '-B', str(build),
                         '-DCMAKE_BUILD_TYPE=Debug', '-DBUILD_TESTING=ON',
                         f'-DTHESEUS_BUILD_KERNEL_STRESS={"ON" if manifest.get("kernel_stress", False) else "OFF"}',
                         f'-DCMAKE_PREFIX_PATH={prefix}', f'-DCMAKE_BUILD_RPATH={prefix}/lib',
                         f'-DCMAKE_INSTALL_RPATH={prefix}/lib',
                         '-DTHESEUS_WITH_PLATO=' + manifest.get('with_plato', 'ON'),
                         '-DSUBCELL_FV_BLENDING=ON', '-DNO_OPT=ON',
                         f'-DAXISYMMETRIC={"ON" if axis else "OFF"}',
                         f'-DPython3_EXECUTABLE={python}',
                         ]
            if axis and manifest.get('flux_dir'):
                configure.extend(['-DTHESEUS_WITH_FLUX=ON', '-DTHESEUS_TEST_FLUX_COUPLING=ON',
                                  '-DFlux_DIR=' + manifest['flux_dir']])
            if manifest.get('mpiexec'):
                configure.append(f'-DMPIEXEC_EXECUTABLE={run / "bin" / "theseus-mpi-launcher"}')
            commands.extend([
                Command('configure-' + label, configure, run, label.capitalize() + ' configuration',
                        ('cmake-version', 'compiler-c', 'compiler-cxx')),
                Command('build-' + label, ['cmake', '--build', str(build), '-j', str(manifest['jobs'])],
                        run, label.capitalize() + ' build', ('configure-' + label,)),
                Command('ctest-' + label, ['ctest', '--test-dir', str(build), '--output-on-failure',
                                         '--no-tests=error'], run, label.capitalize() + ' CTest suite',
                        ('build-' + label, 'python-dependencies')),
            ])
    if manifest.get('suite') == 'prepared':
        for label, directory in manifest['builds'].items():
            commands.append(Command('ctest-' + label,
                ['ctest', '--test-dir', str(directory), '--output-on-failure', '--no-tests=error'],
                run, label.capitalize() + ' CTest suite'))
    commands.extend(integrated_commands(run, manifest, builds))
    commands.extend(suite_recipe_commands(run, manifest, builds))
    return commands


def prepared_builds(args):
    builds = {}
    evidence = {}
    if getattr(args, 'build', None):
        if args.build_standard or args.build_axisymmetric:
            raise ValueError('--build cannot be combined with geometry-specific build options')
        cache_text = (args.build / 'CMakeCache.txt').read_text()
        axis = re.search(r'^AXISYMMETRIC:BOOL=(ON|YES|TRUE|1)$', cache_text, re.MULTILINE | re.IGNORECASE)
        if axis:
            args.build_axisymmetric = args.build
        else:
            args.build_standard = args.build
    if not args.build_standard and not args.build_axisymmetric:
        raise ValueError('Specify at least one prepared build directory.')
    for geometry, directory in [('standard', args.build_standard),
                                ('axisymmetric', args.build_axisymmetric)]:
        if directory is None:
            continue
        directory = directory.resolve()
        cache = directory / 'CMakeCache.txt'
        values = {}
        for line in cache.read_text().splitlines():
            if '=' in line and not line.startswith(('#', '//')):
                key, value = line.split('=', 1)
                values[key.split(':', 1)[0]] = value
        enabled = {'1', 'ON', 'YES', 'TRUE'}
        axis = values.get('AXISYMMETRIC', 'OFF').upper() in enabled
        if axis != (geometry == 'axisymmetric'):
            raise ValueError(f'Wrong geometry for {geometry}: {directory}')
        if args.device == 'cuda' and values.get('ENABLE_CUDA', '').upper() not in enabled:
            raise ValueError(f'CUDA build required: {directory}')
        files = [cache, directory / 'theseus']
        capabilities = getattr(args, 'build_capabilities', {})
        capabilities[geometry] = {'plato': values.get('THESEUS_WITH_PLATO', 'OFF').upper() in enabled,
                                  'flux': values.get('THESEUS_WITH_FLUX', 'OFF').upper() in enabled}
        args.build_capabilities = capabilities
        databases = getattr(args, 'build_databases', {})
        databases[geometry] = build_database(directory, getattr(args, 'prefix', None))
        args.build_databases = databases
        if geometry == 'standard' and capabilities[geometry]['plato']:
            files.append(directory / 'tests/table_lookup_tests')
        for path in files:
            if not path.is_file():
                print(f'WARNING: Missing build executable; affected tests may fail: {path}', file=sys.stderr)
                continue
            evidence[str(path)] = digest(path)
        builds[geometry] = str(directory)
    return builds, evidence


def verify_prepared_builds(manifest):
    for name, expected in manifest.get('build_files', {}).items():
        if digest(Path(name)) != expected:
            raise ValueError(f'Prepared build changed: {name}')


def prepare(args):
    source = args.source.resolve()
    run = args.results.resolve()
    if run == source:
        raise ValueError('Results must be a new directory, not the source checkout itself.')
    excluded_results = str(run.relative_to(source)) if source in run.parents else None
    if excluded_results and '.git' in Path(excluded_results).parts:
        raise ValueError('Results cannot be stored inside .git.')
    suite = getattr(args, 'suite', 'full')
    prefix = args.prefix.resolve() if args.prefix is not None else None
    if suite == 'full' and prefix is None:
        raise ValueError('Fresh full-suite builds require --prefix.')
    if prefix is not None and not prefix.is_dir():
        raise ValueError(f'Missing dependency prefix: {prefix}')
    if getattr(args, 'kernel_stress', False) and suite != 'full':
        raise ValueError('--kernel-stress requires --suite full so CTest executes the stress tests.')
    builds, build_files = prepared_builds(args) if suite in ('integrated', 'prepared') else ({}, {})
    with_plato = discover_plato(prefix) if suite == 'full' else None
    live_source = suite in ('prepared', 'integrated')
    files = {} if live_source else source_files(source, excluded_results)
    # Exclusive creation prevents overlapping runs from overwriting evidence.
    run.mkdir(parents=True, exist_ok=False)
    (run / 'logs').mkdir()
    results = {'state': 'preparing', 'steps': [], 'started': time.time(),
               'suite': suite, 'device': getattr(args, 'device', 'cpu'),
               'mms_level': getattr(args, 'mms_level', 'quick')}
    save_results(run, results)
    try:
        snapshot = source if live_source else run / 'source'
        if not live_source:
            snapshot.mkdir()
            for name in files:
                target = snapshot / name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source / name, target)
                if digest(target) != files[name]['sha256']:
                    raise ValueError(f'Source changed while copying: {name}')
            if source_files(source, excluded_results) != files:
                raise ValueError('Source changed while creating snapshot; start a fresh run.')
        def executable(value):
            found = shutil.which(value)
            if not found:
                raise ValueError(f'Executable not found: {value}')
            return str(Path(found).absolute())
        manifest = {'schema': 1, 'source': str(source), 'files': files,
                    'head': None if live_source else git(source, 'rev-parse', 'HEAD').decode().strip(),
                    'live_source': live_source,
                    'excluded_results': excluded_results,
                    'prefix': str(prefix) if prefix is not None else None, 'python': executable(args.python),
                    'cc': executable(os.environ.get('CC', 'mpicc')) if suite == 'full' else None,
                    'cxx': executable(os.environ.get('CXX', 'mpicxx')) if suite == 'full' else None,
                    'mpiexec': executable(args.mpiexec) if args.mpiexec else None, 'mpi_args': args.mpi_arg,
                    'jobs': args.jobs, 'timeout': args.timeout,
                    'fluxes': getattr(args, 'fluxes', 'all'),
                    'regime': getattr(args, 'regime', 'transonic'), 'ranks': getattr(args, 'ranks', 2),
                    'mms_level': getattr(args, 'mms_level', 'quick'),
                    'kernel_stress': getattr(args, 'kernel_stress', False),
                    'suite': suite, 'device': getattr(args, 'device', 'cpu'),
                    'with_plato': with_plato,
                    'flux_dir': str(args.flux_dir.resolve()) if getattr(args, 'flux_dir', None) else None,
                    'build_capabilities': getattr(args, 'build_capabilities', {}),
                    'build_databases': getattr(args, 'build_databases', {}),
                    'builds': builds, 'build_files': build_files}
        write_json(run / 'manifest.json', manifest)
        (run / 'bin').mkdir()
        if manifest['mpiexec']:
            launcher = run / 'bin/theseus-mpi-launcher'
            write_mpi_launcher(launcher, manifest['python'],
                               snapshot / 'scripts/mpi_launcher.py',
                               manifest['mpiexec'], manifest['mpi_args'])
        if not live_source:
            (snapshot / 'tpl').mkdir(exist_ok=True)
            (snapshot / 'tpl/install').symlink_to(prefix, target_is_directory=True)
        for command in suite_commands(run, manifest):
            command.cwd.mkdir(parents=True, exist_ok=True)
        write_json(run / 'manifest.json', manifest)
        results['excluded_checks'] = manifest.get('excluded_checks', [])
        results['with_plato'] = manifest.get('with_plato', 'ON')
        results['suite'] = suite
        results['device'] = manifest['device']
        results['state'] = 'queued'
        save_results(run, results)
    except BaseException as error:
        results.update(state='failed', error=str(error), finished=time.time())
        save_results(run, results)
        raise
    return run


def execute_step(run, results, name, command, cwd, env, timeout, label=None):
    started = time.monotonic()
    log = run / 'logs' / (name + '.log')
    step = {'name': name, 'command': command, 'cwd': str(cwd),
            'log': str(log.relative_to(run)), 'label': label or name,
            'state': 'running', 'started': time.time()}
    results['steps'].append(step)
    save_results(run, results)
    try:
        with log.open('w') as stream:
            stream.write(f'Working directory: {cwd}\nCommand: {shlex.join(command)}\n\n')
            stream.flush()
            process = subprocess.Popen(command, cwd=cwd, env=env, stdout=stream,
                                       stderr=subprocess.STDOUT, start_new_session=True)
            try:
                code = process.wait(timeout=timeout)
            except BaseException:
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                raise
        step.update(returncode=code, state='passed' if code == 0 else 'failed')
    except (KeyboardInterrupt, InterruptedError) as error:
        step.update(state='interrupted', error=str(error))
        raise
    except Exception as error:
        step.update(state='failed', error=str(error))
    finally:
        step['finished'] = time.time()
        step['elapsed_seconds'] = time.monotonic() - started
        if log.exists():
            step['sha256'] = digest(log)
        save_results(run, results)
    return step['state'] == 'passed'


def verify_snapshot(run, manifest):
    if manifest.get('live_source'):
        return
    for name, expected in manifest["files"].items():
        path = run / "source" / name
        if (not path.is_file() or path.is_symlink() or digest(path) != expected["sha256"]
                or bool(path.stat().st_mode & 0o111) != expected["executable"]):
            raise ValueError(f"Snapshot changed: {name}")


def worker(run):
    manifest = json.loads((run / 'manifest.json').read_text())
    results = json.loads((run / 'results.json').read_text())
    if results['state'] != 'queued':
        raise ValueError('A run may execute only once; use a new results directory.')
    results.update(state='running', pid=os.getpid())
    save_results(run, results)
    def interrupted(signum, frame):
        raise InterruptedError(f"Test suite interrupted by signal {signum}")
    signal.signal(signal.SIGTERM, interrupted)
    env = os.environ.copy()
    env.update(PATH=str(run / 'bin') + os.pathsep + env['PATH'],
               PYTHON=manifest['python'],
               PYVISTA_OFF_SCREEN='true', QT_QPA_PLATFORM='offscreen')
    if manifest.get('mpiexec'):
        env['THESEUS_MPI_LAUNCHER'] = str(run / 'bin/theseus-mpi-launcher')
    if manifest.get('cc'):
        env.update(CC=manifest['cc'], CXX=manifest['cxx'])
    try:
        verify_prepared_builds(manifest)
        outcomes = {}
        for command in suite_commands(run, manifest):
            blockers = [name for name in command.requires if outcomes.get(name) != 'passed']
            if blockers:
                step = {'name': command.name, 'label': command.label, 'command': command.argv,
                        'cwd': str(command.cwd), 'state': 'blocked',
                        'reason': 'Requires passing: ' + ', '.join(blockers)}
                results['steps'].append(step)
                save_results(run, results)
            else:
                execute_step(run, results, command.name, command.argv, command.cwd,
                             env, manifest['timeout'], command.label)
            outcomes[command.name] = results['steps'][-1]['state']
        verify_snapshot(run, manifest)
        verify_prepared_builds(manifest)
        failed = [step for step in results['steps'] if step['state'] != 'passed']
        results['state'] = 'failed' if failed else 'passed'
        if failed:
            results['error'] = (f"{len(failed)} checks failed or blocked. "
                                f"Investigate first: {failed[0]['label']}")
    except BaseException as error:
        results.update(state='failed', error=str(error))
    results['finished'] = time.time()
    save_results(run, results)
    return 0 if results['state'] == 'passed' else 1


def check(run, source):
    manifest = json.loads((run / 'manifest.json').read_text())
    results = json.loads((run / 'results.json').read_text())
    if manifest['schema'] != 1 or results['state'] != 'passed':
        raise ValueError(f"Test suite is not complete and passing: {results['state']}")
    if manifest.get('suite', 'full') != 'full':
        raise ValueError('Integrated-only results are not a full-suite commit gate.')
    if manifest.get('fluxes', 'all').strip().lower() != 'all':
        raise ValueError('Commit-gating full suite requires the default all-flux selection.')
    expected = suite_commands(run, manifest)
    steps = results['steps']
    if len(steps) != len(expected):
        raise ValueError('Incomplete suite results.')
    for step, (name, command, cwd, label, requires) in zip(steps, expected):
        if (step['name'] != name or step['command'] != command or step['cwd'] != str(cwd)
                or step['state'] != 'passed' or step.get('returncode') != 0):
            raise ValueError(f'Missing or failing result: {name}')
        if digest(run / step['log']) != step['sha256']:
            raise ValueError(f'Log changed since completion: {name}')
    verify_snapshot(run, manifest)
    differences = changed_files(manifest['files'], source_files(source, manifest.get('excluded_results')))
    material = [name for name in differences if not documentation(name)]
    if material:
        raise ValueError('Results are stale; source differs: ' + ', '.join(material))
    print('PASS: full suite completed; current implementation and tests match the snapshot.')
    if differences:
        print('Documentation changes require review: ' + ', '.join(differences))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['run', 'start', 'check', 'list', 'show',
                                          'run-test', '_worker'])
    parser.add_argument('test', nargs='?', help='recipe id for show or run-test')
    parser.add_argument('--source', type=Path, default=ROOT)
    parser.add_argument('--results', type=Path)
    parser.add_argument('--prefix', type=Path)
    parser.add_argument('--flux-dir', type=Path, help='Installed Flux CMake package directory; enable runtime coupling in the full axisymmetric build')
    parser.add_argument('--python', default=sys.executable)
    parser.add_argument('--mpiexec', help='Exceptional MPI executable override; normal users omit this so run_theseus selects the platform launcher')
    parser.add_argument('--suite', choices=['full', 'integrated', 'prepared'], default='full')
    parser.add_argument('--build', type=Path, help='Test all registered checks for this existing build; detect geometry from CMakeCache.txt; do not rebuild')
    parser.add_argument('--kernel-stress', action='store_true',
                        help='Opt in to building and running the numerical kernel stress tests (full suite only)')
    parser.add_argument('--build-standard', type=Path)
    parser.add_argument('--build-axisymmetric', type=Path)
    parser.add_argument('--device', choices=['cpu', 'cuda'], default='cpu')
    parser.add_argument('--mms-level', choices=['quick', 'qualification'], default='quick',
                        help='MMS coverage inside the broad suite; unrelated tests are unchanged')
    parser.add_argument('--fluxes', default='all', help='All or comma-separated production fluxes for recipes with flux selection')
    parser.add_argument('--regime', choices=('subsonic', 'transonic', 'supersonic'), default='transonic',
                        help='Mach regime for extended MMS matrix recipes')
    parser.add_argument('--degrees', default='1,2,3,4,5', help='CNS matrix polynomial-degree subset')
    parser.add_argument('--cells', default='12,18,27,40,60,90', help='Matrix cells per direction, or geometric')
    parser.add_argument('--mesh-levels', type=int, default=5, help='CNS matrix refinement count (at least 3)')
    parser.add_argument('--start-level', type=int, default=1, help='CNS matrix first serial refinement level')
    parser.add_argument('--base-cells', type=int, default=3, help='CNS matrix base cells per direction')
    parser.add_argument('--reference-dt', type=float, default=.001, help='CNS matrix P3/24-cell timestep anchor')
    parser.add_argument('--final-time', type=float, default=.2, help='CNS matrix physical final time')
    parser.add_argument('--ranks', type=int, default=2,
                        help='MPI ranks for direct recipe execution (default: 2)')
    parser.add_argument('--mpi-arg', action='append', default=[])
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--timeout', type=float, default=3600,
                        help='Maximum seconds per command, including its child processes')
    args = parser.parse_args()
    try:
        if args.action in {'list', 'show', 'run-test'}:
            recipes = load_recipes(args.source)
            recipe_suites = load_recipe_suites(args.source, recipes)
            if args.action == 'list':
                if args.test is not None:
                    parser.error('list does not accept a recipe id')
                print_recipe_list(recipes, recipe_suites)
                return 0
            if args.test is None:
                parser.error(f'{args.action} requires a recipe id')
            if args.action == 'show':
                recipe = next((item for item in recipes if item['id'] == args.test), None)
                suite = next((item for item in recipe_suites if item['id'] == args.test), None)
                if recipe is None and suite is None:
                    raise ValueError(f'Unknown recipe or suite: {args.test}')
                if recipe is not None:
                    show_recipe(recipe)
                else:
                    show_recipe_suite(suite, recipes)
                return 0
            if args.results is None or args.ranks < 1:
                parser.error('run-test requires --results and positive --ranks')
            if args.mpi_arg and not args.mpiexec:
                parser.error('--mpi-arg requires the exceptional --mpiexec override')
            suite = next((item for item in recipe_suites if item['id'] == args.test), None)
            if suite is not None:
                return run_recipe_suite(suite, recipes, args)
            return run_recipe(select_recipe(recipes, args.test), args)
        if args.results is None:
            parser.error(f'{args.action} requires --results')
        if args.action == 'check':
            return check(args.results.resolve(), args.source.resolve())
        if args.action == '_worker':
            return worker(args.results.resolve())
        if args.jobs < 1 or args.timeout <= 0:
            parser.error('run/start require positive --jobs and positive --timeout')
        if args.build:
            args.suite = 'prepared'
        if args.suite == 'full' and (args.device != 'cpu' or args.build_standard or args.build_axisymmetric):
            parser.error('Prepared builds and GPU selection require --suite integrated.')
        if args.mpi_arg and not args.mpiexec:
            args.mpiexec = 'mpiexec'
        run = prepare(args)
        if args.action == 'run':
            return worker(run)
        # Use the selected source tree; full runs use their frozen snapshot.
        saved_manifest = json.loads((run / 'manifest.json').read_text())
        runner = execution_source(run, saved_manifest) / 'scripts/run_tests.py'
        with (run / 'launcher.log').open('w') as log:
            process = subprocess.Popen([sys.executable, str(runner),
                                        '_worker', '--results', str(run)],
                                       stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                       start_new_session=True)
        print(f'Started test suite PID {process.pid}. Status: {run / "summary.txt"}')
        return 0
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        print(f'Test runner error: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
