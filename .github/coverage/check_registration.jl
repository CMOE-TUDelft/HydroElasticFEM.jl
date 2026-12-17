# Static checks on the test suite, run in CI before the tests:
#
# 1. Registration: every Julia file under `test/` is reachable from
#    `test/runtests.jl` through literal `include` calls.
# 2. Seeded randomness: no file of the suite (the files under `test/` and
#    the files they include from elsewhere, such as `verification/`) calls a
#    random-number function without an explicit local RNG. A call counts as
#    seeded when its first positional argument is a variable whose name
#    contains `rng` or an inline seeded constructor such as `Xoshiro(2026)`.
#    The check reads the syntax tree, so comments and strings never match;
#    it does not track what an `rng` variable is bound to. Exceptions are
#    listed under `[unseeded_rng]` in `allowlist.toml`, with a reason.

import TOML

cd(joinpath(@__DIR__, "..", ".."))

const ALLOWLIST = let file = joinpath(@__DIR__, "allowlist.toml")
  isfile(file) ? get(TOML.parsefile(file), "unseeded_rng", Dict()) : Dict()
end

const RNG_FUNCTIONS = Set([:rand, :randn, :randexp, :randperm, :randcycle,
  :randsubseq, :randstring, :bitrand, :shuffle, :sprand, :sprandn,
  :rand!, :randn!, :randexp!, :randperm!, :randcycle!, :randsubseq!,
  :shuffle!])
const SEEDED_CONSTRUCTORS = Set([:Xoshiro, :MersenneTwister, :StableRNG])

# `f` or `Module.f` -> :f
function callee_name(f)
  f isa Symbol && return f
  if f isa Expr && f.head == :. && f.args[end] isa QuoteNode
    return f.args[end].value
  end
  return nothing
end

function is_seeded_rng(arg)
  arg isa Symbol && return occursin("rng", lowercase(string(arg)))
  arg isa Expr && arg.head == :call || return false
  return callee_name(arg.args[1]) in SEEDED_CONSTRUCTORS &&
         length(arg.args) >= 2
end

function unseeded_calls!(out, ex, line=Ref(0))
  if ex isa LineNumberNode
    line[] = ex.line
    return out
  end
  ex isa Expr || return out
  if ex.head == :call && callee_name(ex.args[1]) in RNG_FUNCTIONS
    positional = filter(a -> !(a isa Expr && a.head == :parameters),
                        ex.args[2:end])
    if isempty(positional) || !is_seeded_rng(positional[1])
      push!(out, (line[], string(ex)))
    end
  end
  foreach(a -> unseeded_calls!(out, a, line), ex.args)
  return out
end

# `include("file.jl")` or `include(joinpath(@__DIR__, "a", "b.jl"))`.
function include_target(arg, dir; literal_only)
  arg isa String && return normpath(joinpath(dir, arg))
  literal_only && return nothing
  if arg isa Expr && arg.head == :call && arg.args[1] == :joinpath &&
     length(arg.args) >= 2
    first = arg.args[2]
    rest = arg.args[3:end]
    if first isa Expr && first.head == :macrocall &&
       first.args[1] == Symbol("@__DIR__") && all(x -> x isa String, rest)
      return normpath(joinpath(dir, rest...))
    end
  end
  return nothing
end

function includes(path; literal_only)
  out = String[]
  function walk(ex)
    ex isa Expr || return
    if ex.head == :call && length(ex.args) == 2 && ex.args[1] == :include
      t = include_target(ex.args[2], dirname(path); literal_only)
      t === nothing || push!(out, t)
    end
    foreach(walk, ex.args)
  end
  walk(Meta.parseall(read(path, String); filename=path))
  return out
end

# Registration: literal includes, within `test/`.
reachable = Set{String}()
function visit(path)
  path = normpath(path)
  path in reachable && return
  isfile(path) || error("Included test file does not exist: $path")
  push!(reachable, path)
  for child in includes(path; literal_only=true)
    startswith(child, "test/") && visit(child)
  end
end

visit("test/runtests.jl")
files = Set(normpath(joinpath(dir, file)) for (dir, _, names) in walkdir("test")
            for file in names if endswith(file, ".jl"))
unexpected = setdiff(files, reachable)
isempty(unexpected) || error("Unregistered test files: $(join(sort!(collect(unexpected)), ", "))")
println("Registered $(length(intersect(files, reachable))) of $(length(files)) test files.")

# Seeded randomness: every test file plus the files the suite includes
# from outside `test/`.
suite = Set(files)
queue = collect(files)
while !isempty(queue)
  for child in includes(popfirst!(queue); literal_only=false)
    if !(child in suite) && isfile(child)
      push!(suite, child)
      push!(queue, child)
    end
  end
end
unseeded = String[]
for path in sort!(collect(suite))
  haskey(ALLOWLIST, path) && continue
  ex = Meta.parseall(read(path, String); filename=path)
  for (line, call) in unseeded_calls!([], ex)
    push!(unseeded, "$path:$line: $call")
  end
end
isempty(unseeded) || error("Random-number calls without an explicit " *
  "seeded RNG (pass `rng = Random.Xoshiro(seed)` as the first argument, " *
  "or list the file under [unseeded_rng] in allowlist.toml with a " *
  "reason):\n  " * join(unseeded, "\n  "))
println("Checked $(length(suite)) files for unseeded random-number calls.")
