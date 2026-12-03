# Compares the probabilities of `analyze chimera` with CHMMera.jl.
#
# `src/commands/analyze/chimera_hmm.rs` is a port of the default model of
# CHMMera.jl. This script runs CHMMera.jl on the made-up sequences of the
# tests of that file and prints its probabilities beside the numbers the
# tests hold. Run it after a change of the model, and after a new version
# of CHMMera.jl:
#
#     julia -e 'using Pkg; Pkg.activate(temp=true);
#               Pkg.add(url="https://github.com/MurrellGroup/CHMMera.jl");
#               include("scripts/compare-chimera-with-chmmera.jl")'
#
# It ends with an error when a number differs by more than 1e-9.

using CHMMera
using Printf

"The sequence with A put for C, G or T, and C for A, at the given places (counted from 1)."
function changed(sequence::String, places::Vector{Int})
    bases = collect(sequence)
    for place in places
        bases[place] = bases[place] == 'A' ? 'C' : 'A'
    end
    return String(bases)
end

first_allele = repeat("ACGTTGCA", 12)
second_allele = changed(first_allele, [6, 15, 24, 61, 71, 89])
third_allele = changed(first_allele, [31, 41])
# Three bases of each allele; one base of the second; the first itself.
joined = first_allele[1:48] * second_allele[49:end]
near = changed(first_allele, [89])

"A case: its name, the queries, the references, and what the port gives."
struct Case
    name::String
    queries::Vector{String}
    references::Vector{String}
    expected::Vector{Float64}
end

cases = [
    Case("the example of the README",
        ["ACGTACACCAAT", "ACCACCACCAGT"],
        ["ACGTACGTACGT", "ACCACCACCAAT"],
        [0.9803892191253195, 0.038225053651507974]),
    Case("six bases",
        ["AAAAAA", "CCCAAA"],
        ["AAAAAA", "CCCCCC"],
        [0.0004487375633620994, 0.9297915682129402]),
    Case("two alleles of 96 bases",
        [joined, near, first_allele],
        [first_allele, second_allele],
        [0.9996164523715904, 0.06853158350692849, 0.0015185830857804938]),
    Case("three alleles of 96 bases",
        [joined, near, first_allele],
        [first_allele, second_allele, third_allele],
        [0.999160238940934, 0.03138264785171032, 0.0019573876247264517]),
]

function compare(cases::Vector{Case})
    worst = 0.0
    for case in cases
        println(case.name)
        found = get_chimera_probabilities(case.queries, case.references)
        for (number, (here, there)) in enumerate(zip(case.expected, found))
            difference = abs(here - there)
            worst = max(worst, difference)
            @printf("  sequence %d  immunediscover %.16f  CHMMera.jl %.16f  difference %.1e\n",
                number, here, there, difference)
        end
    end
    return worst
end

worst = compare(cases)
@printf("Largest difference: %.1e\n", worst)
worst <= 1e-9 || error("The port and CHMMera.jl differ.")
println("The port gives the numbers of CHMMera.jl.")
