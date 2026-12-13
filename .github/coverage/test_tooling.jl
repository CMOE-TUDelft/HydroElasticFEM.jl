using Test

const TOOL_DIR = @__DIR__
const PROJECT = abspath(TOOL_DIR)

function run_tool(root, script)
  cmd = `$(Base.julia_cmd()) --startup-file=no --project=$PROJECT $script`
  out, err = IOBuffer(), IOBuffer()
  process = run(pipeline(ignorestatus(cmd); stdout=out, stderr=err))
  return success(process), String(take!(out)), String(take!(err))
end

mktempdir() do root
  tools = joinpath(root, ".github", "coverage")
  mkpath(tools)
  for file in ("check_registration.jl", "report.jl")
    cp(joinpath(TOOL_DIR, file), joinpath(tools, file))
  end
  tests = joinpath(root, "test")
  mkpath(tests)
  write(joinpath(tests, "runtests.jl"), "include(\"included.jl\")\n")
  write(joinpath(tests, "included.jl"), "nothing\n")
  check = joinpath(tools, "check_registration.jl")

  @testset "Test registration" begin
    ok, out, _ = run_tool(root, check)
    @test ok && occursin("Registered 2 of 2", out)
    write(joinpath(tests, "forgotten.jl"), "nothing\n")
    ok, _, err = run_tool(root, check)
    @test !ok && occursin("forgotten.jl", err)
    rm(joinpath(tests, "forgotten.jl"))
    mkpath(joinpath(tests, "Physics"))
    write(joinpath(tests, "Physics", "FESpaceAssemblyTests.jl"), "nothing\n")
    ok, _, err = run_tool(root, check)
    @test !ok && occursin("Physics/FESpaceAssemblyTests.jl", err)
    rm(joinpath(tests, "Physics", "FESpaceAssemblyTests.jl"))
    write(joinpath(tests, "runtests.jl"), "include(\"missing.jl\")\n")
    ok, _, err = run_tool(root, check)
    @test !ok && occursin("missing.jl", err)
  end

  @testset "Coverage reports" begin
    src = joinpath(root, "src")
    mkpath(src)
    write(joinpath(src, "hit.jl"), "function hit()\n  42\nend\n")
    write(joinpath(src, "missing.jl"), "function missing()\n  1\nend\n")
    report = joinpath(tools, "report.jl")
    ok, _, err = run_tool(root, report)
    @test !ok && occursin("No source coverage files", err)
    write(joinpath(src, "hit.jl.cov"),
          "        1 function hit()\n        0   42\n        - end\n")
    ok, out, err = run_tool(root, report)
    @test ok
    @test occursin(r"src/hit\.jl.*\| yes \|", out)
    @test occursin(r"src/missing\.jl.*\| no \|", out)
    @test isfile(joinpath(root, "lcov.info"))
  end
end
