################################################################################
# MultiStateSystems.jl                                                         #
# A Julia package to solve multi-state system models, often found in           #
# reliability engineering.                                                     #
# See https://github.com/timmyfaraday/MultiStateSystems.jl                     #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.3.0 - init                                                                #
# v0.4.0 - concrete aliases, abstract structure function                       #
################################################################################

# abstract types ###############################################################
abstract type AbstractInfo end

abstract type AbstractDistribution end

abstract type AbstractUGF end

abstract type AbstractStructureFunction end

abstract type AbstractNetwork{T} <: Graphs.AbstractGraph{T} end

abstract type AbstractSTD{T} <: Graphs.AbstractGraph{T} end

abstract type AbstractStochasticProcess end
abstract type AbstractMarkovProcess <: AbstractStochasticProcess end
abstract type AbstractSemiMarkovProcess <: AbstractStochasticProcess end

# type aliases #################################################################
const UIE = Union{Int,Graphs.AbstractEdge}

const LibDict = Dict{UIE,Vector{Int}}
const PropDict = Dict{Symbol,Any}

# broadcasting #################################################################
Broadcast.broadcastable(dst::AbstractDistribution) = Ref(dst)
Broadcast.broadcastable(std::AbstractSTD) = Ref(std)
