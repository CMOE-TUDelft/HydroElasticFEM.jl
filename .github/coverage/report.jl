using CoverageTools
using Printf

cd(joinpath(@__DIR__, "..", ".."))

raw_files = [joinpath(dir, file) for (dir, _, files) in walkdir("src")
             for file in files if occursin(r"\.jl(\.\d+)?\.cov$", file)]
isempty(raw_files) && error("No source coverage files found; run Pkg.test with coverage=true first")

coverage = sort!(process_folder("src"); by = fc -> fc.filename)
CoverageTools.LCOV.writefile("lcov.info", coverage)

println("# Line coverage")
println()
println("CoverageTools 1.4.2 estimates executable lines from source as well as Julia counters.")
println("A missing raw .cov record does not prove a file was never executed.")
println("Line estimates can differ from actual executable lines; no branch coverage is measured.")
println()
println("| Source | Covered / estimated lines | Coverage | Raw record |")
println("|---|---:|---:|---|")

for fc in coverage
  covered, total = get_summary(fc)
  raw = any(path -> startswith(path, fc.filename * ".") &&
                    occursin(r"\.jl(\.\d+)?\.cov$", path), raw_files)
  percent = total == 0 ? "n/a" : @sprintf("%.2f%%", 100 * covered / total)
  println("| `$(fc.filename)` | $covered / $total | $percent | $(raw ? "yes" : "no") |")
end

covered, total = get_summary(coverage)
total > 0 || error("No executable lines found in the coverage report")
@printf("\nTotal: %d / %d estimated lines (%.2f%%).\n",
        covered, total, 100 * covered / total)
