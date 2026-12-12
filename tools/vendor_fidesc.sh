#!/bin/bash
# tools/vendor_fidesc.sh -- copy fidesc's library sources into src/fidesc/.
#
#   tools/vendor_fidesc.sh <fidesc-checkout>   copy them from a clean fidesc checkout
#   tools/vendor_fidesc.sh --list              print the names of the vendored files
#   tools/vendor_fidesc.sh --check             check src/fidesc against that list and
#                                              against the md5 table of VENDORED.md
#
# fidesc (github.com/davidrpenas/fidesc, a separate repository of the author,
# not public) is the C11 translation of fides 0.8.2.
# lib_hpcopt compiles the files fidesc's own Makefile builds libfidesc.so from --
# every src/*.c, the headers, and scipy's brentq.c, which fidesc vendors -- with
# lib_hpcopt's own flags (Makefile FIDESC_SRC, CMakeLists.txt hpcopt_fidesc).
# They are flattened into one directory: every quoted #include in them names a
# file of that same directory. Nothing in src/fidesc/ is edited by hand: a fix
# goes into fidesc, with a test there, and is copied again with this script.
#
# The file lists are explicit. A file fidesc adds or removes stops the copy, so
# it can neither join nor leave the build unnoticed: change FIDESC_SRC_C,
# FIDESC_SRC_H or FIDESC_OTHER here, FIDESC_SRC in the Makefile and
# HPCOPT_SRC_FIDESC in CMakeLists.txt together (suite block 1fv and
# validation/cmake_source_parity.sh compare them).
#
# The copy also brings fidesc's linked-BLAS reference fixture (its one tracked
# file named linked_ref.json) to validation/fidesc_linked_ref.json.
#
# This script never deletes. After a copy, run `make clean` before the next
# make: the Makefile does not read its -MMD .d files, so objects built from the
# old headers would stay in the binary.
#
# VENDOR_FIDESC_ROOT replaces the repository root (the directory above tools/);
# suite block 1fv points it at a scratch copy for its negative cases.
set -euo pipefail
export LC_ALL=C

ROOT=${VENDOR_FIDESC_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
DEST=$ROOT/src/fidesc
FIXTURE_DEST=$ROOT/validation/fidesc_linked_ref.json
# The fixture as the md5 table names it, relative to src/fidesc.
FIXTURE_REL=../../validation/fidesc_linked_ref.json

# fidesc's src/*.c: FX_SRC of its Makefile, $(sort $(wildcard src/*.c)).
FIDESC_SRC_C=(blas.c bounds.c clock.c eval.c hessian.c hessinit.c l2spec.c lapack.c
              loop.c md5.c optimizer.c options.c pyops_export.c roots.c stepops.c
              steps.c subproblem1d.c subproblem_bounded.c subproblem_nd.c trace.c
              trust_region.c version.c)
# fidesc's src/*.h: part of FX_HDR of its Makefile.
FIDESC_SRC_H=(fidesc_internal.h pyops.h)
# The other files, as "<name in src/fidesc>:<path in the fidesc checkout>".
FIDESC_OTHER=("fidesc.h:include/fidesc.h"
              "brentq.c:third_party/scipy/brentq.c"
              "zeros.h:third_party/scipy/zeros.h"
              "LICENSE.scipy.txt:third_party/scipy/LICENSE.txt"
              "MANIFEST.scipy:third_party/scipy/MANIFEST")
# The lines of fidesc's Makefile that say libfidesc.so is built from exactly
# src/*.c, those headers and scipy's brentq.c. If one changes, so may the set.
FIDESC_MAKE_LINES=('FX_SRC      := $(sort $(wildcard src/*.c))'
                   'FX_HDR      := include/fidesc.h $(wildcard src/*.h) $(SCIPY_DIR)/zeros.h'
                   'SCIPY_OBJ   := build/obj/scipy/brentq.o')

die() { echo "vendor_fidesc: $*" >&2; exit 1; }

# Every vendored file name (VENDORED.md excluded), sorted.
vendored_list() {
    local e
    { printf '%s\n' "${FIDESC_SRC_C[@]}" "${FIDESC_SRC_H[@]}"
      for e in "${FIDESC_OTHER[@]}"; do echo "${e%%:*}"; done; } | sort
}

# The path in the fidesc checkout of a vendored name.
source_of() {
    local e
    for e in "${FIDESC_OTHER[@]}"; do
        if [ "${e%%:*}" = "$1" ]; then echo "${e#*:}"; return 0; fi
    done
    echo "src/$1"
}

# What src/fidesc holds, minus VENDORED.md and the .o/.d files a make writes there.
dest_files() {
    ( cd "$DEST" && ls -A ) | grep -v -e '^VENDORED\.md$' -e '\.o$' -e '\.d$' | sort || true
}

check() {
    local fail=0 d table expect got out
    if [ ! -d "$DEST" ]; then
        echo "FAIL: src/fidesc is missing (copy it with tools/vendor_fidesc.sh <fidesc-checkout>)"
        return 1
    fi
    if [ ! -f "$DEST/VENDORED.md" ]; then
        echo "FAIL: src/fidesc/VENDORED.md is missing"
        return 1
    fi
    if d=$(diff <(vendored_list) <(dest_files)); then
        echo "ok  : src/fidesc holds the $(vendored_list | wc -l) vendored files and VENDORED.md, nothing else"
    else
        echo "FAIL: src/fidesc is not the vendored list (< list only, > directory only):"
        echo "$d" | grep '^[<>]' | sed 's/^/      /'
        fail=1
    fi
    if grep -Eq '^- fidesc commit: [0-9a-f]{40}$' "$DEST/VENDORED.md"; then
        echo "ok  : VENDORED.md names fidesc commit $(sed -n 's/^- fidesc commit: //p' "$DEST/VENDORED.md")"
    else
        echo "FAIL: VENDORED.md has no '- fidesc commit: <40 hex digits>' line"
        fail=1
    fi
    table=$(awk '/^```md5$/ { p = 1; next } /^```$/ { p = 0 } p' "$DEST/VENDORED.md")
    expect=$( { vendored_list; echo "$FIXTURE_REL"; } | sort)
    got=$(echo "$table" | awk 'NF { print $2 }' | sort)
    if [ "$expect" != "$got" ]; then
        echo "FAIL: the md5 table of VENDORED.md does not name exactly the vendored files and $FIXTURE_REL"
        fail=1
    elif out=$(cd "$DEST" && echo "$table" | md5sum -c --quiet 2>&1); then
        echo "ok  : every vendored file and the fixture has the md5 it was copied with ($(echo "$table" | grep -c .) files)"
    else
        echo "FAIL: files changed since the copy (src/fidesc is never edited by hand: fix fidesc, copy again):"
        echo "$out" | sed 's/^/      /'
        fail=1
    fi
    return $fail
}

write_vendored_md() {   # <checkout as given> <sha> <commit date> <fixture path in fidesc>
    local n
    {
        echo "# Vendored fidesc"
        echo
        echo "This directory is a copy of fidesc's library sources, made by"
        echo "\`tools/vendor_fidesc.sh\`. Do not edit these files by hand: fix fidesc (with a"
        echo "test there), copy again, and run \`make clean\` before the next \`make\`."
        echo "Suite block 1fv checks every file against the md5 table below."
        echo
        echo "- fidesc commit: $2"
        echo "- fidesc commit date: $3"
        echo "- copied: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
        echo "- command: tools/vendor_fidesc.sh $1"
        echo "- source: github.com/davidrpenas/fidesc"
        echo
        echo "| file here | file in fidesc |"
        echo "| --- | --- |"
        for n in $(vendored_list); do echo "| \`$n\` | \`$(source_of "$n")\` |"; done
        echo "| \`$FIXTURE_REL\` | \`$4\` |"
        echo
        echo "\`brentq.c\` and \`zeros.h\` are scipy's, vendored verbatim by fidesc (BSD-3:"
        echo "\`LICENSE.scipy.txt\`; provenance and checksums: \`MANIFEST.scipy\`)."
        echo
        echo '```md5'
        ( cd "$DEST" && md5sum $(vendored_list) "$FIXTURE_REL" )
        echo '```'
    } > "$DEST/VENDORED.md"
}

vendor() {
    local ck l d n fx extra sha cdate
    [ -d "$1" ] || die "no such directory: $1"
    ck=$(cd "$1" && pwd -P)   # -P: git prints the physical top, so a checkout reached through a symlink still matches
    git -C "$ck" rev-parse --git-dir >/dev/null 2>&1 || die "$ck is not a git checkout"
    [ "$(git -C "$ck" rev-parse --show-toplevel)" = "$ck" ] || die "$ck is not the top of its checkout"
    git -C "$ck" diff --quiet HEAD -- || die "$ck has uncommitted changes: commit them in fidesc first"
    [ -z "$(git -C "$ck" status --porcelain --untracked-files=all -- src include third_party/scipy Makefile)" ] ||
        die "$ck has untracked files under src/, include/ or third_party/scipy/: commit or move them in fidesc first"
    for l in "${FIDESC_MAKE_LINES[@]}"; do
        grep -qxF -- "$l" "$ck/Makefile" ||
            die "fidesc's Makefile has no line '$l': libfidesc.so may be built from another file set now; update the lists here, FIDESC_SRC in the Makefile and HPCOPT_SRC_FIDESC in CMakeLists.txt"
    done
    if ! d=$(diff <(printf '%s\n' "${FIDESC_SRC_C[@]}" "${FIDESC_SRC_H[@]}" | sort) \
                  <(git -C "$ck" ls-files -- 'src/*.c' 'src/*.h' | awk -F/ 'NF == 2 { print $2 }' | sort)); then
        die "fidesc's src/ is not FIDESC_SRC_C + FIDESC_SRC_H (< here only, > fidesc only): $(echo "$d" | grep '^[<>]' | tr '\n' ' ')"
    fi
    for n in $(vendored_list); do
        git -C "$ck" ls-files --error-unmatch -- "$(source_of "$n")" >/dev/null 2>&1 ||
            die "$(source_of "$n") is not a tracked file of $ck"
    done
    grep -q 'FX_BLAS_LINKED' "$ck/src/blas.c" ||
        die "src/blas.c of $ck has no FX_BLAS_LINKED backend: copy a fidesc commit that has it"
    ( cd "$ck/third_party/scipy" && grep -v -e '^#' -e '^$' MANIFEST | md5sum -c --quiet ) ||
        die "third_party/scipy of $ck does not match its MANIFEST"
    fx=$(git -C "$ck" ls-files | grep -E '(^|/)linked_ref\.json$' || true)
    [ "$(echo "$fx" | grep -c .)" -eq 1 ] ||
        die "expected exactly one tracked linked_ref.json in $ck, found: ${fx:-none}"
    if [ -d "$DEST" ]; then
        extra=$(comm -13 <(vendored_list) <(dest_files))
        [ -z "$extra" ] ||
            die "src/fidesc holds files that are not in the list: $(echo $extra); move them out of src/fidesc (git mv or git rm --cached first if tracked; this script never deletes), then copy again"
    fi
    mkdir -p "$DEST" "$(dirname "$FIXTURE_DEST")"
    for n in $(vendored_list); do
        cp "$ck/$(source_of "$n")" "$DEST/$n"
        chmod 644 "$DEST/$n"
    done
    cp "$ck/$fx" "$FIXTURE_DEST"
    chmod 644 "$FIXTURE_DEST"
    sha=$(git -C "$ck" rev-parse HEAD)
    cdate=$(git -C "$ck" log -1 --format=%cI)
    write_vendored_md "$1" "$sha" "$cdate" "$fx"
    echo "vendored fidesc $sha: $(vendored_list | wc -l) files into src/fidesc, $fx to validation/fidesc_linked_ref.json"
    echo "next: run 'make clean' before the next make (the Makefile does not track header dependencies)"
}

case "${1:-}" in
    --list)  vendored_list ;;
    --check) check ;;
    ""|-*)   echo "usage: tools/vendor_fidesc.sh <fidesc-checkout> | --list | --check" >&2; exit 2 ;;
    *)       vendor "$1" ;;
esac
