#!/usr/bin/env python3
"""Every output format string of ONE output.c, with the stream it goes to.

    python3 extract_formats.py <output.c> [--provenance]  ->  TSV: stream<TAB>function<TAB>format

The format is the concatenation of the string literals of the call, exactly as
they are spelled in the source (C escapes kept). The stream is decided by the
function and the FILE* the call writes through, which is how output.c has
always been organised: one routine per kind of file, p3 the file it opened,
initprintfile_ the one routine that opens four (p3 convergence, p5 percentage,
p6 gantt, p7 hyper_gantt), and every other routine with a p3 a logfile writer.
sprintf/snprintf build paths and are ignored, except inside the MATLAB writers
where they build pieces of the .m text ("(fragment)").

The inventories formats_<version>.tsv are this script's output on each
historical output.c; test_output_manifest.py pins formats_head.tsv to the
current source and requires a delta for every difference between versions.
"""
import hashlib
import re
import sys

STREAMS = {
    ("initprintfile_", "p3"): "convergence.csv",
    ("initprintfile_", "p5"): "percentage.csv",
    ("initprintfile_", "p6"): "gantt.csv",
    ("initprintfile_", "p7"): "hyper_gantt.csv",
    ("printiteration_", None): "convergence.csv",
    ("printiterationcess_", None): "convergence.csv",
    ("extendconvergencemaxtime", None): "convergence.csv",
    ("printgant_", None): "gantt.csv",
    ("printganthyper_", None): "hyper_gantt.csv",
    ("printpercentage_", None): "percentage.csv",
    ("matlab_plot_file", None): "convergence.m",
    ("matlab_plot_file_gant", None): "gantt.m",
    ("matlab_plot_file_porcentage", None): "percentage.m",
    ("matlab_plot_file_hyper_gant", None): "hyper_gantt.m",          # v2023 only
    ("matlab_plot_file_hyper_gant_adapt", None): "hyper_gantt.m",    # v2023 only
    ("matlab_plot_file_hyper_gant_final", None): "hyper_gantt.m",    # v2023 only
    ("improvelocalsolver_", None): "ls_audit.csv",
}
MATLAB = ("matlab_plot_file", "matlab_plot_file_gant", "matlab_plot_file_porcentage",
          "matlab_plot_file_hyper_gant", "matlab_plot_file_hyper_gant_adapt",
          "matlab_plot_file_hyper_gant_final")

CALL_RE = re.compile(r'\b(fprintf|printf|sprintf|snprintf|fputs|puts)\s*\(')
FUNC_RE = re.compile(r'^[A-Za-z_][\w \t\*]*?\b([A-Za-z_]\w*)\s*\([^;{}]*\)\s*\{', re.M)
LIT_RE = re.compile(r'"((?:[^"\\]|\\.)*)"')


def strip_comments(s):
    out, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        if c in '"\'':
            j = i + 1
            while j < n and s[j] != c:
                j += 2 if s[j] == '\\' else 1
            out.append(s[i:j + 1])
            i = j + 1
        elif s.startswith('/*', i):
            j = s.find('*/', i + 2)
            j = n if j < 0 else j
            out.append('\n' * s.count('\n', i, j + 2))
            i = j + 2
        elif s.startswith('//', i):
            j = s.find('\n', i)
            i = n if j < 0 else j
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def _calls(text):
    funcs = [(m.start(), m.group(1)) for m in FUNC_RE.finditer(text)]
    for m in CALL_RE.finditer(text):
        i = j = m.end()
        depth, n = 1, len(text)
        while j < n and depth:
            c = text[j]
            if c == '"':
                j += 1
                while j < n and text[j] != '"':
                    j += 2 if text[j] == '\\' else 1
            elif c == '(':
                depth += 1
            elif c == ')':
                depth -= 1
            j += 1
        args = text[i:j - 1]
        fmt = ''.join(LIT_RE.findall(args))
        if not fmt:
            continue
        func = '?'
        for pos, name in funcs:
            if pos < m.start():
                func = name
        kind = m.group(1)
        var = None
        if kind == 'fprintf':
            var = args.split(',')[0].strip()
        elif kind == 'fputs':
            var = args.rsplit(',', 1)[-1].strip()
        yield kind, func, var, fmt


def _stream(kind, func, var):
    if kind in ('printf', 'puts'):
        return 'stdout'
    if var == 'stderr':
        return 'stderr'
    if kind in ('sprintf', 'snprintf'):
        return (STREAMS[(func, None)] + '(fragment)') if func in MATLAB else None
    if (func, var) in STREAMS:
        return STREAMS[(func, var)]
    if (func, None) in STREAMS:
        return STREAMS[(func, None)]
    return 'logfile'


def extract(path):
    text = open(path, encoding='latin-1').read().replace('\r', '')
    text = re.sub(r'#if\s+0\b.*?#endif', '', strip_comments(text), flags=re.S)
    rows = set()
    for kind, func, var, fmt in _calls(text):
        st = _stream(kind, func, var)
        if st is not None:
            rows.add((st, func, fmt))
    return sorted(rows)


def main(argv):
    path = argv[1]
    if '--provenance' in argv:
        md5 = hashlib.md5(open(path, 'rb').read()).hexdigest()
        print('# source: %s md5 %s' % (path, md5))
    for st, func, fmt in extract(path):
        print('%s\t%s\t%s' % (st, func, fmt))


if __name__ == '__main__':
    main(sys.argv)
