"""printf formats -> regular expressions, and a matcher for whole output lines.

A logfile or stdout LINE is often written by several calls: XSOLUTION is one
fprintf for the label, one per coordinate and one for the newline; a refset
dump is one fprintf per member with a newline every ten. So a format is cut at
its newlines into PIECES: a piece followed by a newline in its format is
TERMINATED, the last one of a format with no trailing newline is OPEN. A line
then matches when it is any number of open pieces followed by one terminated
piece. The common case -- one fprintf, one line -- is tried first and alone.
"""
import re

_CONV = re.compile(r"%([-+ #0]*)(\d+|\*)?(?:\.(\d+|\*))?(hh|h|ll|l|L|z|j|t)?([diouxXeEfFgGaAcsp%])")
_ESC = {"n": "\n", "t": "\t", "r": "\r", "\\": "\\", '"': '"', "'": "'",
        "a": "\a", "b": "\b", "f": "\f", "v": "\v"}


def c_unescape(lit):
    """The body of a C string literal -> the text it denotes."""
    out, i, n = [], 0, len(lit)
    while i < n:
        c = lit[i]
        if c != "\\" or i + 1 >= n:
            out.append(c)
            i += 1
            continue
        nx = lit[i + 1]
        if nx == "x":
            j = i + 2
            while j < n and lit[j] in "0123456789abcdefABCDEF":
                j += 1
            out.append(chr(int(lit[i + 2:j], 16)))
            i = j
        elif nx in "01234567":
            j = i + 1
            while j < n and j < i + 4 and lit[j] in "01234567":
                j += 1
            out.append(chr(int(lit[i + 1:j], 8)))
            i = j
        else:
            out.append(_ESC.get(nx, nx))
            i += 2
    return "".join(out)


def _conv(flags, width, prec, length, conv):
    pad = " *" if (width and width != "*" and "0" not in flags and "-" not in flags) else ""
    if conv == "%":
        return "%"
    if conv in "diu":
        return pad + r"[-+]?\d+"
    if conv in "xX":
        return pad + r"[0-9a-fA-F]+"
    if conv == "o":
        return pad + r"[0-7]+"
    if conv == "c":
        return "."
    if conv == "s":
        return ".*?"
    if conv == "p":
        return r"\S+"
    p = 6 if prec in (None, "*") else int(prec)
    frac = (r"\.\d{%d}" % p) if p > 0 else ""
    if conv in "fF":
        return pad + r"-?(?:\d+%s|inf|nan)" % frac
    if conv in "eE":
        return pad + r"-?(?:\d%s[eE][-+]\d{2,3}|inf|nan)" % frac
    return pad + r"-?(?:[0-9a-fA-Fx.pP+-]+|inf|nan)"          # g G a A


def fmt_to_regex(text):
    """printf format TEXT (already unescaped) -> regex body, no anchors."""
    out, pos = [], 0
    for m in _CONV.finditer(text):
        out.append(re.escape(text[pos:m.start()]))
        out.append(_conv(*m.groups()))
        pos = m.end()
    out.append(re.escape(text[pos:]))
    return "".join(out)


def pieces(text):
    parts = text.split("\n")
    res = []
    for k, p in enumerate(parts):
        terminated = k < len(parts) - 1
        if p == "" and not terminated:
            continue
        res.append((fmt_to_regex(p), terminated))
    return res


class LineMatcher(object):
    """Callable: does one output line come out of these formats?"""

    def __init__(self, fmts, extra=()):
        term, opn = set(), set()
        for f in fmts:
            for rx, t in pieces(c_unescape(f)):
                if t:
                    term.add(rx)
                elif rx and re.fullmatch(rx, "") is None:
                    opn.add(rx)
        self.single = [re.compile("^" + rx + "$") for rx in sorted(term)]
        self.composite = None
        if opn:
            self.composite = re.compile("^(?:%s)*(?:%s)$" % (
                "|".join("(?:%s)" % rx for rx in sorted(opn)),
                "|".join("(?:%s)" % rx for rx in sorted(term))))
        self.extra = [re.compile(x) for x in extra]

    def __call__(self, line):
        for rx in self.single:
            if rx.match(line):
                return True
        if self.composite is not None and self.composite.match(line):
            return True
        return any(rx.match(line) for rx in self.extra)
