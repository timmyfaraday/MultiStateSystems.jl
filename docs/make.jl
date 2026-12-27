using Documenter
using MultiStateSystems

makedocs(
    modules     = [MultiStateSystems],
    format      = Documenter.HTML(mathengine = Documenter.MathJax()),
    sitename    = "MultiStateSystems.jl",
    authors     = "Tom Van Acker, Glenn Emmers",
    checkdocs   = :exports,
    pages       = [ "Home"              => "index.md",
                    "Getting Started"   => "start.md",
                    "Manual"            =>
                         ["State-Transition Diagrams"  => "std.md",
                          "Distributions"              => "distributions.md",
                          "Stochastic Processes"       => "process.md",
                          "Networks"                   => "network.md",
                          "Dependence"                 => "dependence.md",
                          "Generating Functions"       => "ugf.md",
                          "Indices"                    => "indices.md",
                          "DCIDE"                      => "dcide.md"],
                    "Examples"          => "examples.md",
                    "Developer"         =>
                         ["Developer's Guide"          => "guide.md",
                          "Mathematical Background"    => "math.md"]
                  ]
)

deploydocs(
     repo = "github.com/timmyfaraday/MultiStateSystems.jl.git",
     devbranch = "main"
)
