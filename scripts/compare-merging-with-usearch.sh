#!/bin/sh
# Compare `immunediscover preprocess merge-pairs` with usearch on the same
# read pairs. Only numbers are printed: how many pairs each program merged
# and in how many merged reads the bases and the qualities are the same.
# No read and no read name is shown, so the result can be passed on.
#
#   scripts/compare-merging-with-usearch.sh                      the synthetic pairs of the tests
#   scripts/compare-merging-with-usearch.sh R1.fastq.gz R2.fastq.gz   your own run (first 200,000 pairs)
#
# Settings, as variables before the command:
#   USEARCH=/path/to/usearch     the usearch program (default: usearch on the PATH)
#   IMMUNEDISCOVER=/path/to/it   (default: immunediscover on the PATH)
#   PAIRS=200000                 how many pairs from the start of the files are compared
#   MERGE_OPTIONS="..."          further options for immunediscover, e.g. "--max-quality 41"
#   USEARCH_OPTIONS="..."        further options for usearch
set -eu

here=$(cd "$(dirname "$0")" && pwd)
r1=${1:-$here/../tests/data/pairs/R1.fastq}
r2=${2:-$here/../tests/data/pairs/R2.fastq}
usearch=${USEARCH:-usearch}
immunediscover=${IMMUNEDISCOVER:-immunediscover}
pairs=${PAIRS:-200000}

for program in "$usearch" "$immunediscover"; do
    command -v "$program" >/dev/null 2>&1 || {
        echo "error: '$program' was not found. Give its place with USEARCH=... or IMMUNEDISCOVER=... before the command." >&2
        exit 1
    }
done
for file in "$r1" "$r2"; do
    [ -r "$file" ] || { echo "error: $file cannot be read." >&2; exit 1; }
done

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# The first pairs of both files, unpacked: usearch does not read every
# compressed file, and both programs must see the same pairs.
unpacked() {
    case "$1" in
        *.gz) gzip -dc "$1" ;;
        *) cat "$1" ;;
    esac
}
unpacked "$r1" | head -n $((pairs * 4)) > "$work/R1.fastq" || true
unpacked "$r2" | head -n $((pairs * 4)) > "$work/R2.fastq" || true

# shellcheck disable=SC2086
"$usearch" -fastq_mergepairs "$work/R1.fastq" -reverse "$work/R2.fastq" \
    -fastqout "$work/usearch.fastq" -threads 1 ${USEARCH_OPTIONS:-} > "$work/usearch.log" 2>&1 || {
    echo "error: usearch failed; its last lines were:" >&2
    tail -n 5 "$work/usearch.log" >&2
    exit 1
}
# shellcheck disable=SC2086
"$immunediscover" --no-log --no-plot preprocess merge-pairs "$work/R1.fastq" "$work/R2.fastq" \
    "$work/immunediscover.fastq" --max-differences 5 ${MERGE_OPTIONS:-} > "$work/immunediscover.log" 2>&1 || {
    echo "error: immunediscover failed:" >&2
    tail -n 5 "$work/immunediscover.log" >&2
    exit 1
}

echo "usearch:        $("$usearch" --version 2>/dev/null | head -n 1)"
echo "immunediscover: $("$immunediscover" --version 2>/dev/null | head -n 1)"
echo "pairs compared: $(($(wc -l < "$work/R1.fastq") / 4))"
echo

awk '
    function name_of(line) { sub(/^@/, "", line); sub(/[ \t;].*$/, "", line); return line }
    FNR == NR {
        if (FNR % 4 == 1) n = name_of($0)
        else if (FNR % 4 == 2) bases[n] = $0
        else if (FNR % 4 == 0) { qualities[n] = $0; by_usearch++ }
        next
    }
    FNR % 4 == 1 { n = name_of($0) }
    FNR % 4 == 2 { b = $0 }
    FNR % 4 == 0 {
        by_us++
        if (!(n in bases)) next
        both++
        if (bases[n] == b) {
            same_bases++
            if (qualities[n] == $0) same_all++
            else {
                # Largest difference between two qualities of this read.
                worst = 0
                for (i = 1; i <= length($0); i++) {
                    a = substr($0, i, 1); u = substr(qualities[n], i, 1)
                    if (a != u) {
                        d = ord[a] - ord[u]; if (d < 0) d = -d
                        if (d > worst) worst = d
                    }
                }
                by_worst[worst]++
            }
        } else if (length(bases[n]) != length(b)) other_length++
        else other_bases++
    }
    BEGIN { for (i = 33; i < 127; i++) ord[sprintf("%c", i)] = i }
    END {
        printf "merged by usearch:                 %d\n", by_usearch
        printf "merged by immunediscover:          %d\n", by_us
        printf "merged by both:                    %d\n", both
        printf "  same bases and same qualities:   %d\n", same_all
        printf "  same bases, other qualities:     %d\n", same_bases - same_all
        for (d = 1; d <= 93; d++) if (d in by_worst)
            printf "    largest difference of %2d:      %d\n", d, by_worst[d]
        printf "  same length, other bases:        %d\n", other_bases
        printf "  other length:                    %d\n", other_length
        if (by_usearch == by_us && both == by_us && same_all == both)
            print "\nThe two programs give the same merged reads."
        else
            print "\nThe two programs differ; the numbers above say where."
    }
' "$work/usearch.fastq" "$work/immunediscover.fastq"
