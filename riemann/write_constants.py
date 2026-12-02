"""
Generate the <solver>_constants.py modules from the header comments of the
Fortran Riemann solvers in src/.

Each solver's header gives its sizes and the names of its q and aux fields:

    ! waves: 3
    ! equations: 4
    ! aux fields: 2           (optional)

    ! Conserved quantities:
    !       1 density
    !       2 x_momentum
    !       ...

    ! Auxiliary variables:    ("Auxiliary fields:" is also accepted)
    !       1 impedance
    !       ...

Field names must be valid Python identifiers.  A constants module is written
for every compiled solver module in clawpack.riemann whose source has such a
header, and for every existing constants module.  The module name matches the
solver module: rpn2_acoustics_ptwise.f90 -> acoustics_2D_ptwise_constants.py.

Usage, from a source checkout with clawpack.riemann installed:

    python write_constants.py            # rewrite the constants modules
    python write_constants.py --check    # report modules that are out of date

A header that cannot be parsed raises an error naming the file and line.
"""
import argparse
import os
import pkgutil
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC_DIR = os.path.join(HERE, os.pardir, 'src')

# Old module names kept as deprecated aliases; they are written by hand.
DEPRECATED_ALIASES = {'mhd_1D': 'mhd_roe_1D',
                      'acoustics_ptwise_2D': 'acoustics_2D_ptwise'}

# Python modules in clawpack.riemann that are not compiled solvers.
NOT_SOLVERS = {'riemann_tools', 'riemann_interactive', 'setup', 'static',
               'write_constants', 'mappedGrid'}

PREFIX = {'1D': 'rp1', '2D': 'rpn2', '3D': 'rpn3'}

_COMMENT = r'^[!cC*]\s*'
_SIZE = {key: re.compile(_COMMENT + label + r':\s*(\d+)\s*$', re.IGNORECASE)
         for key, label in [('num_waves', 'waves'),
                            ('num_eqn', 'equations'),
                            ('num_aux', 'aux fields')]}
_BLOCK = {'q': re.compile(_COMMENT + r'conserved quantities:\s*$',
                          re.IGNORECASE),
          'aux': re.compile(_COMMENT + r'auxiliary (variables|fields):\s*$',
                            re.IGNORECASE)}
_ITEM = re.compile(_COMMENT + r'(\d+)\s+(.*?)\s*$')


def source_file(module):
    """Fortran file that defines the normal solver of a module, e.g.
    'acoustics_2D_ptwise' -> 'rpn2_acoustics_ptwise.f90'."""
    m = re.match(r'^(.*)_([123]D)(_ptwise)?$', module)
    if m is None:
        raise ValueError('cannot tell the dimension of module %r' % module)
    name, dim, ptwise = m.group(1), m.group(2), m.group(3) or ''
    return '%s_%s%s.f90' % (PREFIX[dim], name, ptwise)


def parse_header(path):
    """Return the sizes and field names given in a solver's header, or None
    if the file has no "equations:" line."""
    info = {'q': [], 'aux': []}
    block = None
    with open(path, errors='replace') as f:
        for lineno, line in enumerate(f, 1):
            line = line.rstrip('\n')
            where = '%s:%d' % (path, lineno)
            if block is not None:
                m = _ITEM.match(line)
                if m:
                    index, name = int(m.group(1)), m.group(2)
                    if not name.isidentifier():
                        raise ValueError('%s: field name %r is not a Python '
                                         'identifier' % (where, name))
                    expected = len(info[block]) + 1
                    if index != expected:
                        raise ValueError('%s: field number %d, expected %d'
                                         % (where, index, expected))
                    info[block].append(name)
                    continue
                block = None
            for key, pattern in _SIZE.items():
                m = pattern.match(line)
                if m:
                    if key in info:
                        raise ValueError('%s: second "%s" line' % (where, key))
                    info[key] = int(m.group(1))
            for key, pattern in _BLOCK.items():
                if pattern.match(line):
                    if info[key]:
                        raise ValueError('%s: second %s block' % (where, key))
                    block = key
    if 'num_eqn' not in info:
        return None
    if 'num_waves' not in info:
        raise ValueError('%s: has "equations:" but no "waves:" line' % path)
    if len(info['q']) != info['num_eqn']:
        raise ValueError('%s: "equations: %d" but %d conserved quantities'
                         % (path, info['num_eqn'], len(info['q'])))
    if 'num_aux' in info and len(info['aux']) not in (0, info['num_aux']):
        raise ValueError('%s: "aux fields: %d" but %d auxiliary variables'
                         % (path, info['num_aux'], len(info['aux'])))
    return info


def module_text(info):
    lines = ['num_waves = %d' % info['num_waves'],
             'num_eqn   = %d' % info['num_eqn']]
    if 'num_aux' in info:
        lines.append('num_aux   = %d' % info['num_aux'])
    lines += ['', '# Conserved quantities']
    lines += ['%s = %d' % (name, i) for i, name in enumerate(info['q'])]
    lines.append('')
    if info['aux']:
        lines.append('# Auxiliary variables')
        lines += ['%s = %d' % (name, i) for i, name in enumerate(info['aux'])]
    return '\n'.join(lines) + '\n'


def target_modules(out_dir):
    """Compiled solver modules plus existing constants modules."""
    import clawpack.riemann
    names = set()
    for m in pkgutil.iter_modules(clawpack.riemann.__path__):
        if m.name in NOT_SOLVERS:
            continue
        if m.name.endswith('_constants'):
            names.add(m.name[:-len('_constants')])
        elif not m.name.endswith('_py'):
            names.add(m.name)
    for fn in os.listdir(out_dir):
        if fn.endswith('_constants.py') and fn != 'write_constants.py':
            names.add(fn[:-len('_constants.py')])
    return sorted(names - set(DEPRECATED_ALIASES))


def generate(src_dir=SRC_DIR, out_dir=HERE):
    """Return {constants file path: expected text} and the list of modules
    whose source has no header."""
    expected, no_header = {}, []
    for module in target_modules(out_dir):
        path = os.path.join(src_dir, source_file(module))
        if not os.path.exists(path):
            raise FileNotFoundError('module %s: no source file %s'
                                    % (module, path))
        info = parse_header(path)
        out = os.path.join(out_dir, module + '_constants.py')
        if info is None:
            if os.path.exists(out):
                raise ValueError('%s exists but %s has no header'
                                 % (out, path))
            no_header.append(module)
            continue
        expected[out] = module_text(info)
    return expected, no_header


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--check', action='store_true',
                        help='list out-of-date modules and exit 1 if any')
    parser.add_argument('--src', default=SRC_DIR,
                        help='directory with the Fortran sources')
    parser.add_argument('--out', default=HERE,
                        help='directory for the constants modules')
    args = parser.parse_args(argv)

    expected, no_header = generate(args.src, args.out)
    stale = []
    for path, text in sorted(expected.items()):
        current = open(path).read() if os.path.exists(path) else None
        if current == text:
            continue
        stale.append(path)
        if not args.check:
            with open(path, 'w') as f:
                f.write(text)
            print('wrote', os.path.relpath(path))
    if no_header:
        print('no header, skipped:', ', '.join(no_header))
    if args.check:
        for path in stale:
            print('out of date:', os.path.relpath(path))
        return 1 if stale else 0
    return 0


if __name__ == '__main__':
    sys.exit(main())
