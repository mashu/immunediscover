# Compares `immunediscover preprocess merge-pairs` with PEAR on a run.
#
# PEAR (Zhang, Kobert, Flouri and Stamatakis, Bioinformatics 2014) merges
# a pair whenever its best overlap passes a statistical test. This
# program merges a pair when exactly one way of laying its two reads on
# each other keeps the limits on the overlap (`--min-overlap`,
# `--min-identity`, `--max-differences`). On a run with long overlaps PEAR
# therefore merges more pairs. This script says how many more, and which
# settings close the gap.
#
# It merges the pairs once with PEAR and once per setting with
# immunediscover, and prints for every setting
#
#   - how many pairs were merged, and what became of the others;
#   - how many of the pairs PEAR merged are merged here too;
#   - for the pairs both merged: whether the merged reads are the same.
#
# Only counts are printed: no read, no name, nothing of the donors.
#
#     julia scripts/compare-merging-with-pear.jl R1.fastq.gz R2.fastq.gz
#
# Options, after the two files:
#
#     --work DIR            where the merged files are written (default: a new temporary folder)
#     --threads N           threads for PEAR (default: all)
#     --pear PATH           the PEAR program (default: pear)
#     --immunediscover PATH this program (default: immunediscover)
#
# Julia alone is needed, no packages; `gzip` must be installed to read
# gzipped files. PEAR's output of an earlier run in --work is used again.

using Printf

"A setting to try: what it is called, and the options it stands for."
struct Setting
    name::String
    options::Vector{String}
end

"What a merger made of the pairs."
struct Merged
    "Name of the pair => (hash of the merged read, its length)."
    reads::Dict{String,Tuple{UInt64,Int}}
    "What became of the pairs that were not merged, by reason, as the program reports it."
    left_out::Vector{Pair{String,Int}}
    "Pairs in the run, as the program reports it (0 when it does not)."
    pairs::Int
end

"The settings that are tried, from this program's own to ever looser shares."
const SETTINGS = [
    Setting("as usearch is set (5 differences, 90 % identity)", ["--max-differences", "5"]),
    Setting("as the program is set (any number of differences, 90 % identity)", String[]),
    Setting("any number of differences, 80 % identity", ["--min-identity", "0.8"]),
    Setting("any number of differences, 70 % identity", ["--min-identity", "0.7"]),
    # A lower share needs a longer overlap: the program refuses limits
    # that two unrelated reads keep by chance.
    Setting("any number of differences, 60 % identity on 30 bases or more", ["--min-identity", "0.6", "--min-overlap", "30"]),
    Setting("any number of differences, 50 % identity on 60 bases or more", ["--min-identity", "0.5", "--min-overlap", "60"]),
]

"Open a file of reads for reading, gzipped or not."
lines_of(path::String) = endswith(path, ".gz") ? eachline(`gzip -dc $path`) : eachline(path)

"The name of a read from its header line: what stands before the first blank."
function name_of(header::AbstractString)
    stop = findfirst(isspace, header)
    return String(stop === nothing ? header[2:end] : header[2:prevind(header, stop)])
end

"The merged reads of a FASTQ file, by name."
function merged_reads(path::String)
    reads = Dict{String,Tuple{UInt64,Int}}()
    name = ""
    for (number, line) in enumerate(lines_of(path))
        place = mod1(number, 4)
        if place == 1
            name = name_of(line)
        elseif place == 2
            reads[name] = (hash(line), length(line))
        end
    end
    return reads
end

"A number written with commas, as a number."
number_of(text::AbstractString) = parse(Int, replace(text, "," => ""))

"What `preprocess merge-pairs` said became of the pairs: the pairs of the run and the reasons."
function report_of(said::String)
    pairs = 0
    left_out = Pair{String,Int}[]
    inside = false
    for line in split(said, '\n')
        heading = match(r"What became of the read pairs \(([\d,]+) pairs\)", line)
        if heading !== nothing
            pairs = number_of(heading.captures[1])
            inside = true
            continue
        end
        inside || continue
        row = match(r"^\s+(.*?)\s+([\d,]+)\s+[\d.]+ %\s*$", line)
        if row === nothing
            inside = false
        elseif row.captures[1] != "merged"
            push!(left_out, String(row.captures[1]) => number_of(row.captures[2]))
        end
    end
    return pairs, left_out
end

"Merge the pairs with PEAR, unless that was done in `work` before."
function with_pear(pear::String, r1::String, r2::String, work::String, threads::Int)
    assembled = joinpath(work, "pear.assembled.fastq")
    if !isfile(assembled)
        println("Merging with PEAR ...")
        log = joinpath(work, "pear.log")
        run(pipeline(`$pear -f $r1 -r $r2 -o $(joinpath(work, "pear")) -j $threads`; stdout = log, stderr = log))
    else
        println("Using PEAR's merged reads of an earlier run in $work")
    end
    return Merged(merged_reads(assembled), Pair{String,Int}[], 0)
end

"Merge the pairs with this program under a setting."
function with_immunediscover(program::String, r1::String, r2::String, work::String, number::Int, setting::Setting)
    output = joinpath(work, "immunediscover-$number.fastq.gz")
    said = joinpath(work, "immunediscover-$number.log")
    run(pipeline(`$program preprocess merge-pairs $r1 $r2 $output $(setting.options) --plain-names --no-log --color never`; stdout = said, stderr = said))
    pairs, left_out = report_of(read(said, String))
    return Merged(merged_reads(output), left_out, pairs)
end

percent(part::Integer, whole::Integer) = whole == 0 ? "   n/a" : @sprintf("%5.1f %%", 100 * part / whole)

"The value below which `share` of the sorted values lie."
quantile_of(sorted::Vector{Int}, share::Float64) = isempty(sorted) ? 0 : sorted[clamp(ceil(Int, share * length(sorted)), 1, length(sorted))]

"Lengths as a line: the smallest, the quartiles, the largest."
function lengths_line(lengths::Vector{Int})
    isempty(lengths) && return "none"
    sorted = sort(lengths)
    return @sprintf("%d reads; length %d to %d, half of them between %d and %d, median %d",
        length(sorted), first(sorted), last(sorted), quantile_of(sorted, 0.25), quantile_of(sorted, 0.75), quantile_of(sorted, 0.5))
end

"Print how one setting compares with PEAR."
function compare(setting::Setting, ours::Merged, pear::Merged)
    both = same = same_length = 0
    for (name, (bases, length)) in ours.reads
        theirs = get(pear.reads, name, nothing)
        theirs === nothing && continue
        both += 1
        if theirs[1] == bases
            same += 1
        elseif theirs[2] == length
            same_length += 1
        end
    end
    merged = length(ours.reads)
    by_pear = length(pear.reads)
    println()
    println(setting.name)
    isempty(setting.options) || println("  options: ", join(setting.options, " "))
    @printf("  merged here:                      %9d  %s of the pairs\n", merged, percent(merged, ours.pairs))
    for (reason, pairs) in ours.left_out
        @printf("    not merged, %-21s %9d  %s of the pairs\n", reason * ":", pairs, percent(pairs, ours.pairs))
    end
    @printf("  merged by PEAR and here:          %9d  %s of what PEAR merged\n", both, percent(both, by_pear))
    @printf("  merged by PEAR only:              %9d  %s of what PEAR merged\n", by_pear - both, percent(by_pear - both, by_pear))
    @printf("  merged here only:                 %9d\n", merged - both)
    @printf("  of the pairs both merged:\n")
    @printf("    the same read, base for base:   %9d  %s\n", same, percent(same, both))
    @printf("    the same length, other bases:   %9d  %s\n", same_length, percent(same_length, both))
    @printf("    another length:                 %9d  %s\n", both - same - same_length, percent(both - same - same_length, both))
    return both
end

"The value of an option given as `--name value`, or the default."
function option(arguments::Vector{String}, name::String, default::String)
    at = findfirst(==(name), arguments)
    at === nothing && return default
    at < length(arguments) || error("$name needs a value")
    return arguments[at + 1]
end

function main(arguments::Vector{String})
    if length(arguments) < 2 || startswith(arguments[1], "--") || startswith(arguments[2], "--")
        println("usage: julia compare-merging-with-pear.jl R1.fastq.gz R2.fastq.gz [--work DIR] [--threads N] [--pear PATH] [--immunediscover PATH]")
        exit(2)
    end
    r1, r2 = abspath(arguments[1]), abspath(arguments[2])
    work = option(arguments, "--work", "")
    work = isempty(work) ? mktempdir(; cleanup = false) : mkpath(abspath(work))
    threads = parse(Int, option(arguments, "--threads", string(Sys.CPU_THREADS)))
    pear_program = option(arguments, "--pear", "pear")
    program = option(arguments, "--immunediscover", "immunediscover")
    println("Merged files and what the programs said are written to $work")

    pear = with_pear(pear_program, r1, r2, work, threads)
    println("PEAR merged ", length(pear.reads), " pairs")

    last = pear
    for (number, setting) in enumerate(SETTINGS)
        ours = with_immunediscover(program, r1, r2, work, number, setting)
        compare(setting, ours, pear)
        last = ours
    end

    # What PEAR merges that the loosest setting does not: are these the
    # long fragments, whose reads share only a few bases?
    println()
    println("Under the last setting, the merged reads of PEAR by whether they are merged here too:")
    here = [length for (name, (_, length)) in pear.reads if haskey(last.reads, name)]
    only = [length for (name, (_, length)) in pear.reads if !haskey(last.reads, name)]
    println("  merged here too:   ", lengths_line(here))
    println("  merged by PEAR only: ", lengths_line(only))
    println()
    println("A long merged read is a long fragment: its two reads share few bases. If the reads that only PEAR")
    println("merges are the longest, they are lost for want of an overlap; if they are as long as the others,")
    println("their reads differ too much, or their overlap is not found.")
end

main(ARGS)
