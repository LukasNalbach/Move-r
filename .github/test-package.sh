#!/usr/bin/env bash
# tests a package of a release: builds indexes, restores their texts and locates patterns
# usage: test-package.sh <directory of the package>
set -eu
bin=$(cd "$1" && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cd "$dir"

# a FASTA file with 20 similar sequences and a text file
awk 'BEGIN {
    srand(1); split("A C G T", symbols, " ")
    for (i = 0; i < 20000; i++) base[i] = symbols[int(rand() * 4) + 1]
    for (s = 1; s <= 20; s++) {
        printf ">sequence%d\n", s
        for (i = 0; i < 20000; i++) {
            printf "%s", (rand() < 0.001 ? symbols[int(rand() * 4) + 1] : base[i])
            if (i % 80 == 79) printf "\n"
        }
    }
}' > genome.fa

# 100 patterns of 50 symbols of the first sequence, each with one changed symbol
awk 'NR == 1 { next } /^>/ { exit } { text = text $0 } END {
    for (i = 0; i < 100; i++) {
        pattern = substr(text, 150 * i + 1, 50)
        changed = substr(pattern, 25, 1) == "A" ? "C" : "A"
        printf ">pattern%d\n%s%s%s\n", i, substr(pattern, 1, 24), changed, substr(pattern, 26)
    }
}' genome.fa > patterns.fa

"$bin/move-r" build -fasta off genome.fa
"$bin/move-r" revert genome.fa.move-r-locate restored
cmp genome.fa restored

"$bin/move-rb" build genome.fa
"$bin/move-rb" locate -k 1 -d edit -sam occurrences.sam genome.fa.move-rb-locate patterns.fa
found=$(grep -v '^@' occurrences.sam | awk '$3 != "*" { print $1 }' | sort -u | wc -l)
[ "$found" -eq 100 ] || { echo "only $found of 100 patterns were found"; exit 1; }
echo "the package works"
