################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Helpers shared by the example scripts.                                       #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - init                                                                #
################################################################################

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")     # figures go to a file, not to a window

using MultiStateSystems
using AdditionalUnits, Plots, Printf, Unitful

const _MSS = MultiStateSystems

# TABLES AND FIGURES ###########################################################
"the file `name` in the folder `output` beside the script in the folder `dir`"
output_file(dir, name) = joinpath(mkpath(joinpath(dir, "output")), name)

"write the `rows` under the `header` to the comma-separated file `name`, see `output_file`"
function write_csv(dir, name, header, rows)
    open(output_file(dir, name), "w") do io
        println(io, join(header, ","))
        foreach(row -> println(io, join(row, ",")), rows)
    end
    return nothing
end

"round a number to `n` significant digits, for the tables"
sig(x, n=6) = round(x, sigdigits=n)

"write the figure `plt` to the file `name`, see `output_file`"
write_figure(dir, name, plt) = (savefig(plt, output_file(dir, name)); nothing)

"the style every figure shares"
PAPER = (fontfamily = "Computer Modern", framestyle = :box, grid = true, gridalpha = 0.15, linewidth = 1.2,
         markersize = 3.5, markerstrokewidth = 0.8, titlefontsize = 10, guidefontsize = 10, tickfontsize = 8,
         legendfontsize = 8, foreground_color_legend = nothing, background_color_legend = :white,
         margin = 3Plots.mm)

# STATE-TRANSITION DIAGRAMS ####################################################
"the probability over time of state `s` in the solved state-transition diagram `std`"
probability(std, s) = _MSS.get_prop(std, s, :prob)

"the points in time of the solved state-transition diagram `std`, in the unit `u`"
time_of(std, u=u"yr") = ustrip.(u, _MSS.get_prop(std, :time))
