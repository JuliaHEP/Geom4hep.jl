#  Convert a Literate example (docs/src/examples/<name>.lit) into a Markdown page for Documenter
#  (executed, with its output and plots), a Jupyter notebook and a plain Julia script.
#  Usage: julia --project=docs docs/literate.jl <name> [noexec]
#  With `noexec` the page shows the code without running it (examples that need a display, with
#  images made beforehand).
using Literate
name = ARGS[1]
execute = get(ARGS, 2, "") != "noexec"

examplesdir = joinpath(@__DIR__, "src/examples")
println("====> Processing $name")
file = joinpath(examplesdir, "$(name).lit")

if execute
    Literate.markdown(file, examplesdir, name = name, execute = true, documenter = true, credit = true)
else
    Literate.markdown(file, examplesdir, name = name, execute = false, documenter = true, credit = true,
                      codefence = "```julia" => "```")
end
Literate.notebook(file, examplesdir, name = name, execute = false, documenter = true, credit = true)
Literate.script(file, examplesdir, name = name, keep_comments = false, documenter = true, credit = false)
