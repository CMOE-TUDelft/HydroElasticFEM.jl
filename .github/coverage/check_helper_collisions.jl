# Report global names that more than one file of the test suite defines.
#
# `include` evaluates every file in `Main`, whatever testset surrounds the
# call, so a helper defined at the top level of two files is one generic
# function: the later file's method overwrites the earlier one (Julia warns
# "Method definition ... overwritten") and the outcome depends on include
# order. This script follows the literal includes reachable from
# `test/runtests.jl`, including `joinpath(@__DIR__, ...)` paths into
# `verification/` and `examples/`, and lists every global name that more
# than one file binds: functions, macros, types, constants, globals and
# `import ... as` aliases. Bodies of `@testset`, `let`, functions and modules
# are local scopes and are not collected, nor is the body of the
# `if abspath(PROGRAM_FILE) == @__FILE__` script guard, which does not run
# when the file is included.
#
# An alias that every file binds to the same module is not a collision:
# repeating `import M as A` is a no-op, while binding `A` to another module
# would throw. Any other name may appear in several files only if it is
# listed in `ALLOWED` with a reason; the script exits with an error
# otherwise.

cd(joinpath(@__DIR__, "..", ".."))

const ALLOWED = Dict{Symbol,String}()

# Resolve `include` arguments that are string literals or
# `joinpath(@__DIR__, "a", "b", ...)`; anything else is not followed.
function include_target(arg, dir)
  arg isa String && return normpath(joinpath(dir, arg))
  if arg isa Expr && arg.head == :call && arg.args[1] == :joinpath &&
     length(arg.args) >= 2
    first = arg.args[2]
    isdirmacro = first isa Expr && first.head == :macrocall &&
                 first.args[1] == Symbol("@__DIR__")
    rest = arg.args[3:end]
    if isdirmacro && all(x -> x isa String, rest)
      return normpath(joinpath(dir, rest...))
    end
  end
  return nothing
end

function collect_includes!(out, ex, dir)
  ex isa Expr || return out
  if ex.head == :call && length(ex.args) == 2 && ex.args[1] == :include
    target = include_target(ex.args[2], dir)
    target === nothing || push!(out, target)
  end
  foreach(a -> collect_includes!(out, a, dir), ex.args)
  return out
end

# Name bound by a function signature such as `f(x)`, `f(x)::T`,
# `f(x) where T` or `M.f(x)` (the last extends another module: skipped).
function signature_name(sig)
  while sig isa Expr && sig.head in (:where, :(::))
    sig = sig.args[1]
  end
  sig isa Expr && sig.head == :call || return nothing
  f = sig.args[1]
  return f isa Symbol ? f : nothing
end

function lhs_names(lhs)
  lhs isa Symbol && return [lhs]
  lhs isa Expr && lhs.head == :(::) && return lhs_names(lhs.args[1])
  lhs isa Expr && lhs.head == :tuple && return reduce(vcat,
    (lhs_names(a) for a in lhs.args); init=Symbol[])
  return Symbol[]
end

function type_name(head)
  while head isa Expr && head.head in (:<:, :curly)
    head = head.args[1]
  end
  return head isa Symbol ? head : nothing
end

# Collect (name, kind, line) for bindings made in the global scope.
function collect_globals!(out, ex, line=Ref(0))
  if ex isa LineNumberNode
    line[] = ex.line
    return out
  end
  ex isa Expr || return out
  h = ex.head
  if h in (:toplevel, :block)
    foreach(a -> collect_globals!(out, a, line), ex.args)
  elseif h == :if && is_script_guard(ex.args[1])
    length(ex.args) == 3 && collect_globals!(out, ex.args[3], line)
  elseif h == :if || h == :elseif
    foreach(a -> collect_globals!(out, a, line), ex.args[2:end])
  elseif h == :macrocall && ex.args[1] in (
      Symbol("@static"), Symbol("@eval"), Symbol("@doc"),
      GlobalRef(Core, Symbol("@doc")))
    foreach(a -> collect_globals!(out, a, line), ex.args[2:end])
  elseif h == :function || h == :macro
    name = signature_name(ex.args[1])
    if h == :macro && ex.args[1] isa Expr
      name = ex.args[1].args[1]
    end
    name === nothing || push!(out, (name, string(h), line[]))
  elseif h == :(=)
    name = signature_name(ex.args[1])
    if name !== nothing
      push!(out, (name, "function", line[]))
    else
      foreach(n -> push!(out, (n, "global", line[])), lhs_names(ex.args[1]))
    end
  elseif h == :const || h == :global
    for a in ex.args
      if a isa Expr && a.head == :(=)
        foreach(n -> push!(out, (n, string(h), line[])), lhs_names(a.args[1]))
      end
    end
  elseif h == :struct
    name = type_name(ex.args[2])
    name === nothing || push!(out, (name, "struct", line[]))
  elseif h == :abstract || h == :primitive
    name = type_name(ex.args[1])
    name === nothing || push!(out, (name, "type", line[]))
  elseif h == :module
    push!(out, (ex.args[2], "module", line[]))
  elseif h in (:import, :using)
    for a in ex.args
      collect_alias!(out, a, line[])
    end
  end
  return out
end

function is_script_guard(cond)
  cond isa Expr && cond.head == :call && length(cond.args) == 3 &&
    cond.args[1] == :(==) || return false
  lhs, rhs = cond.args[2], cond.args[3]
  return lhs == :(abspath(PROGRAM_FILE)) && rhs isa Expr &&
         rhs.head == :macrocall && rhs.args[1] == Symbol("@__FILE__")
end

function collect_alias!(out, a, line)
  a isa Expr || return
  if a.head == :as
    target = join(string.(a.args[1].args), ".")
    push!(out, (a.args[2], "alias of $target", line))
  elseif a.head == :(:)
    foreach(b -> collect_alias!(out, b, line), a.args[2:end])
  end
end

function scan(root)
  defs = Dict{Symbol,Vector{Tuple{String,String,Int}}}()
  seen = Set{String}()
  queue = [normpath(root)]
  while !isempty(queue)
    path = popfirst!(queue)
    path in seen && continue
    isfile(path) || error("Included file does not exist: $path")
    push!(seen, path)
    ex = Meta.parseall(read(path, String); filename=path)
    for (name, kind, line) in unique(collect_globals!([], ex))
      push!(get!(defs, name, []), (path, kind, line))
    end
    append!(queue, collect_includes!(String[], ex, dirname(path)))
  end
  return defs, seen
end

defs, seen = scan("test/runtests.jl")
# Same-module aliases everywhere: harmless, see the header.
same_alias(sites) = length(unique(s[2] for s in sites)) == 1 &&
                    startswith(sites[1][2], "alias of ")
collisions = sort!([name for (name, sites) in defs
                    if length(unique(first.(sites))) > 1 &&
                       !same_alias(sites)])
unexpected = filter(n -> !haskey(ALLOWED, n), collisions)
for name in collisions
  tag = haskey(ALLOWED, name) ? "allowed: $(ALLOWED[name])" : "COLLISION"
  println("$name ($tag)")
  for (path, kind, line) in defs[name]
    println("    $kind  $path:$line")
  end
end
isempty(unexpected) || error("Global names defined in more than one " *
  "test-suite file: $(join(unexpected, ", "))")
println("Scanned $(length(seen)) files; no unexpected global name collisions.")
