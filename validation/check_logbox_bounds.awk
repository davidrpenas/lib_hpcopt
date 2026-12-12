# validation/check_logbox_bounds.awk -- block 1na.
# THE LOG-BOX BOUNDS GO NOWHERE BUT THE DRAWS. xl_log/xu_log are the sampling
# box the generators draw in (hpcopt_sampling_box fills them); every point of
# the search is in the method's coordinates -- natural, or with <log_search> 1
# the sampling space itself -- and the method's box is problem1%XL/XU, which the
# C side hands over (chargebounds_: the sampling box in the log variant), never
# xl_log/xu_log. So in either variant a statement that clamps, compares or
# computes with them would mix a point and a box chosen apart (the two-map rule,
# internal note 2026-10-20-log-search-design). The statements allowed to name
# them: their declarations and dummy-argument lists, their ALLOCATE and
# DEALLOCATE, hpcopt_sampling_box, the generator calls, and calls that hand them
# on as bare arguments to a routine whose own dummies carry the same names, so
# its body is checked here too (independent review, 2026-10-19).
#
#   awk -f check_logbox_bounds.awk pass=1 FILES... pass=2 FILES...
#
# Pass 1 collects the routines whose dummy lists name them; pass 2 checks every
# statement, continuation lines joined and comments dropped, and prints each one
# outside the allowed shapes. stderr gets "statements files bad"; the exit status
# is 1 when a statement is bad or none was found.
function strip_comment(s,    i, c, q) {
    q = ""
    for (i = 1; i <= length(s); i++) {
        c = substr(s, i, 1)
        if (q != "") { if (c == q) q = ""; continue }
        if (c == "'" || c == "\"") { q = c; continue }
        if (c == "!") return substr(s, 1, i - 1)
    }
    return s
}
function check(stmt, file, line,    n, k, parts, p, name, rest) {
    n = split(tolower(stmt), parts, ";")
    for (k = 1; k <= n; k++) {
        p = parts[k]; gsub(/^[ \t]+|[ \t]+$/, "", p)
        if (p !~ /(^|[^a-z0-9_%])x[lu]_log([^a-z0-9_]|$)/) continue
        if (p ~ /^(recursive[ \t]+)?subroutine[ \t]+[a-z0-9_]+[ \t]*\(/) {
            if (pass == 1) {
                name = p; sub(/^(recursive[ \t]+)?subroutine[ \t]+/, "", name); sub(/[ \t]*\(.*/, "", name)
                passon[name] = 1
            }
            continue
        }
        if (pass == 1) continue
        stmts++; files[file] = 1
        if (p ~ /::/ && p ~ /^(real|double[ \t]+precision|integer|logical|type)/) continue
        if (p ~ /^allocate[ \t]*\([ \t]*x[lu]_log[ \t]*\([ \t]*size[ \t]*\([ \t]*problem1%x[lu][ \t]*\)[ \t]*\)[ \t]*\)$/) continue
        if (p ~ /^if[ \t]*\([ \t]*allocated[ \t]*\([ \t]*x[lu]_log[ \t]*\)[ \t]*\)[ \t]*deallocate[ \t]*\([ \t]*x[lu]_log[ \t]*\)$/) continue
        if (p ~ /^call[ \t]+[a-z0-9_]+[ \t]*\(/) {
            name = p; sub(/^call[ \t]+/, "", name); sub(/[ \t]*\(.*/, "", name)
            if (name in gen || name in passon) {
                rest = p
                while (match(rest, /[(,][ \t]*x[lu]_log[ \t]*[,)]/))
                    rest = substr(rest, 1, RSTART) "@" substr(rest, RSTART + RLENGTH - 1)
                if (rest !~ /(^|[^a-z0-9_%])x[lu]_log([^a-z0-9_]|$)/) continue
            }
        }
        bad++
        printf "%s:%d: %s\n", file, line, substr(p, 1, 200)
    }
}
BEGIN {
    gen["hpcopt_sampling_box"] = 1; gen["random_vector_seed"] = 1; gen["random_vector_5"] = 1
    gen["random_det_vector_5"] = 1; gen["random_det_vector_seed"] = 1; gen["initpopulationgenerate"] = 1
}
FNR == 1 { if (buf != "") check(buf, prevfile, start); buf = ""; prevfile = FILENAME }
{
    s = $0
    if (s ~ /^[ \t]*#/) s = ""
    s = strip_comment(s)
    sub(/[ \t]+$/, "", s)
    if (buf != "") sub(/^[ \t]*&/, "", s)
    else start = FNR
    if (s ~ /&$/) { sub(/&$/, "", s); buf = buf s " "; next }
    buf = buf s
    check(buf, FILENAME, start)
    buf = ""
}
END {
    if (buf != "") check(buf, prevfile, start)
    nf = 0; for (f in files) nf++
    printf "%d %d %d\n", stmts, nf, bad > "/dev/stderr"
    exit (bad > 0 || stmts == 0)
}
