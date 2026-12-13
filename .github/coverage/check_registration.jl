cd(joinpath(@__DIR__, "..", ".."))

reachable = Set{String}()

function visit(path)
  path = normpath(path)
  path in reachable && return
  isfile(path) || error("Included test file does not exist: $path")
  push!(reachable, path)
  function walk(ex)
    ex isa Expr || return
    if ex.head == :call && length(ex.args) == 2 &&
       ex.args[1] == :include && ex.args[2] isa String
      child = normpath(joinpath(dirname(path), ex.args[2]))
      startswith(child, "test/") && visit(child)
    end
    foreach(walk, ex.args)
  end
  walk(Meta.parseall(read(path, String); filename=path))
end

visit("test/runtests.jl")
files = Set(normpath(joinpath(dir, file)) for (dir, _, names) in walkdir("test")
            for file in names if endswith(file, ".jl"))
unexpected = setdiff(files, reachable)
isempty(unexpected) || error("Unregistered test files: $(join(sort!(collect(unexpected)), ", "))")
println("Registered $(length(intersect(files, reachable))) of $(length(files)) test files.")
