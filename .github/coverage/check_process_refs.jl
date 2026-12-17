# Fail when tracked repository content refers to the development process
# instead of describing the code: agent or session identifiers,
# coordinator, PI or handover references, development-notes paths and
# local home directories. The patterns are deliberately narrow so that
# physics text ("coordinate", "π", "batch of waves") does not match.
#
# Scope: tracked files under src, test, docs/src, verification, .github and
# benchmark, plus verification_catalogue.md and NEWS.md (all files under the
# same paths when Git is unavailable). Files listed under
# `[process_references]` in `allowlist.toml` are skipped; each entry states
# why.

import TOML

cd(joinpath(@__DIR__, "..", ".."))

const SCOPE = ["src", "test", "docs/src", "verification", ".github",
               "benchmark", "verification_catalogue.md", "NEWS.md"]

const PATTERNS = [
  "agent identifier" => r"\bagent[ _-]?0[0-9](?![0-9])"i,
  "session identifier" =>
    r"\bs[0-9]-[0-9]{2}[a-z]?\b|\bsession[ -]?[0-9]+\b"i,
  "coordinator reference" => r"\bcoordinators?\b"i,
  "PI reference" =>
    r"\bthe PI\b|\bPI[ -](decision|approval|approved|option|gate)s?\b",
  "handover reference" => r"\bhand-?overs?\b"i,
  "batch identifier" => r"\bbatch[ -][0-9]+\b"i,
  "development-notes path" => Regex(join([raw"agent_dev_notes",
    raw"testing_improvements/", raw"EXECUTION_PLAN\.md",
    raw"AGENT_PROMPTS\.md"], "|")),
  "local home path" => Regex(join([raw"/Users/[A-Za-z0-9._-]+/",
    raw"/home/[a-z_][a-z0-9_-]*/", raw"[A-Za-z]:\\Users\\[A-Za-z]",
    raw"\.copilot/session-state"], "|")),
]

const ALLOWLIST = let file = joinpath(@__DIR__, "allowlist.toml")
  isfile(file) ? get(TOML.parsefile(file), "process_references", Dict()) :
                 Dict()
end

function tracked_files()
  cmd = ignorestatus(`git ls-files -z -- $SCOPE`)
  out = IOBuffer()
  proc = run(pipeline(cmd; stdout=out, stderr=devnull))
  if success(proc)
    return filter(!isempty, split(String(take!(out)), '\0'))
  end
  files = String[]
  for entry in SCOPE
    if isfile(entry)
      push!(files, entry)
    elseif isdir(entry)
      for (dir, _, names) in walkdir(entry), name in names
        push!(files, normpath(joinpath(dir, name)))
      end
    end
  end
  return files
end

files = sort!(tracked_files())
hits = String[]
for path in files
  haskey(ALLOWLIST, path) && continue
  isfile(path) || continue
  bytes = read(path)
  0x00 in bytes && continue                     # binary file
  for (n, line) in enumerate(eachline(IOBuffer(bytes)))
    for (what, re) in PATTERNS
      m = match(re, line)
      m === nothing || push!(hits, "$path:$n: $what \"$(m.match)\"")
    end
  end
end
isempty(hits) || error("Development-process references in tracked " *
  "content; describe the code instead (or list the file under " *
  "[process_references] in allowlist.toml with a reason):\n  " *
  join(hits, "\n  "))
println("Checked $(length(files)) tracked files for development-process " *
        "references.")
