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
  for file in ("check_registration.jl", "check_helper_collisions.jl",
               "check_process_refs.jl", "report.jl", "allowlist.toml")
    cp(joinpath(TOOL_DIR, file), joinpath(tools, file))
  end
  tests = joinpath(root, "test")
  mkpath(tests)
  write(joinpath(tests, "runtests.jl"), "include(\"included.jl\")\n")
  write(joinpath(tests, "included.jl"), "nothing\n")
  check = joinpath(tools, "check_registration.jl")
  allowlist = joinpath(tools, "allowlist.toml")
  allowed = read(allowlist, String)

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
    write(joinpath(tests, "runtests.jl"), "include(\"included.jl\")\n")
  end

  @testset "Seeded randomness" begin
    verif = joinpath(root, "verification")
    mkpath(verif)
    write(joinpath(verif, "script.jl"), "f(rng) = randn(rng, 2)\n")
    seeded = """
      import Random
      include(joinpath(@__DIR__, "..", "verification", "script.jl"))
      rng = Random.Xoshiro(2026)
      x = rand(rng, 3) + randn(Random.Xoshiro(1), 3)
      p = randperm(rng, 4)
      # rand(3) in a comment, and "rand(3)" in a string, are not calls
      s = "rand(3)"
      """
    write(joinpath(tests, "included.jl"), seeded)
    ok, out, _ = run_tool(root, check)
    @test ok && occursin("Checked 3 files", out)
    for call in ("rand(3)", "randn()", "randperm(4)", "Random.shuffle!(v)",
                 "rand(Random.Xoshiro(), 2)", "rand(1:5, 2)")
      write(joinpath(tests, "included.jl"), "x = $call\n")
      ok, _, err = run_tool(root, check)
      @test !ok && occursin("test/included.jl:1", err)
    end
    # Files reached through `joinpath(@__DIR__, ...)` are checked too.
    write(joinpath(tests, "included.jl"), seeded)
    write(joinpath(verif, "script.jl"), "g() = rand(2)\n")
    ok, _, err = run_tool(root, check)
    @test !ok && occursin("verification/script.jl:1", err)
    write(allowlist, replace(allowed, "[unseeded_rng]\n" =>
      "[unseeded_rng]\n\"verification/script.jl\" = \"synthetic\"\n"))
    ok, _, _ = run_tool(root, check)
    @test ok
    write(allowlist, allowed)
    rm(verif; recursive=true)
    write(joinpath(tests, "included.jl"), "nothing\n")
  end

  @testset "Global name collisions" begin
    collisions = joinpath(tools, "check_helper_collisions.jl")
    write(joinpath(tests, "runtests.jl"), """
      using Test
      include("included.jl")
      @testset "b" include("other.jl")
      """)
    write(joinpath(tests, "included.jl"), """
      import Base.Math as BM
      helper(x) = x
      @testset "local" begin
        inner() = 1
      end
      let; local_only() = 2; end
      if abspath(PROGRAM_FILE) == @__FILE__
        result = 1
      end
      """)
    write(joinpath(tests, "other.jl"), """
      import Base.Math as BM
      other_helper(x) = 2x
      inner() = 3
      local_only = 4
      result = 5
      """)
    ok, out, _ = run_tool(root, collisions)
    @test ok && occursin("Scanned 3 files", out)
    write(joinpath(tests, "other.jl"), "function helper(x)\n  2x\nend\n")
    ok, _, err = run_tool(root, collisions)
    @test !ok && occursin("helper", err)
    write(joinpath(tests, "other.jl"), "const helper = 1\n")
    ok, _, err = run_tool(root, collisions)
    @test !ok && occursin("helper", err)
    write(joinpath(tests, "other.jl"), "import Base.Iterators as BM\n")
    ok, _, err = run_tool(root, collisions)
    @test !ok && occursin("BM", err)
    write(joinpath(tests, "runtests.jl"), "include(\"included.jl\")\n")
    write(joinpath(tests, "included.jl"), "nothing\n")
    rm(joinpath(tests, "other.jl"))
  end

  @testset "Development-process references" begin
    refs = joinpath(tools, "check_process_refs.jl")
    src = joinpath(root, "src")
    mkpath(src)
    clean = """
      # Coordinate transformation; the PIV data; ϕ = π/2; a batch of waves.
      # Sessions of measurements; hand-tuned penalty; reagent 05 is absent.
      """
    write(joinpath(src, "physics.jl"), clean)
    ok, out, _ = run_tool(root, refs)
    @test ok && occursin("Checked", out)
    for text in ("# Agent 05 owns this", "# see s3-02", "# coordinator",
                 "# approved by the PI", "# see the handover",
                 "# after batch 1",
                 "# notes/agent_dev_notes/plan.md",
                 "# /Users/someone/repo/file.jl",
                 "# C:\\Users\\someone\\repo")
      write(joinpath(src, "physics.jl"), clean * text * "\n")
      ok, _, err = run_tool(root, refs)
      @test !ok && occursin("src/physics.jl:3", err)
    end
    # Paths outside the scope are not checked.
    write(joinpath(src, "physics.jl"), clean)
    write(joinpath(root, "notes.md"), "Agent 05 handover\n")
    ok, _, _ = run_tool(root, refs)
    @test ok
    write(joinpath(root, "NEWS.md"), "Agent 05 handover\n")
    ok, _, err = run_tool(root, refs)
    @test !ok && occursin("NEWS.md:1", err)
    write(allowlist, replace(allowed, "[process_references]\n" =>
      "[process_references]\n\"NEWS.md\" = \"synthetic\"\n"))
    ok, _, _ = run_tool(root, refs)
    @test ok
    write(allowlist, allowed)
    rm(joinpath(root, "NEWS.md"))
    rm(src; recursive=true)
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
