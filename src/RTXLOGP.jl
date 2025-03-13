module RTXLOGP

using CSV, TypedTables, Polynomials, Statistics, LinearAlgebra
export xlogp
const DIRCONFIG = joinpath(@__DIR__(), "..", "config")
# const LIBXLOGP = CSV.read(joinpath(DIRCONFIG, "LIBXLOGP.txt"), Table; delim = "\t")
const XLOGP = if Sys.iswindows()
    "xlogp3.win32"
elseif Sys.ismac()
    "xlogp3.Mac"
elseif Sys.ARCH == :x86_64
    "xlogp3.lnx.x86_64"
else
    "xlogp3.lnx.x86"
end

function write_smi(s)
    open(joinpath(DIRCONFIG, "smile.smi"), "w") do f
        write(f, s)
    end
end

function write_smi(s::Vector)
    open(joinpath(DIRCONFIG, "smile.smi"), "w") do f
        write(f, join(s, "\n"))
    end
end

# record/search xlogp
function xlogp(s)
    write_smi(s)
    # use MolecularGraph instead of Openbabel?
    run(Cmd(["obabel", joinpath(DIRCONFIG, "smile.smi"), "-o", "sdf", "-O", joinpath(DIRCONFIG, "sdf.sdf"), "--gen2d"]))
    run(Cmd([XLOGP, joinpath(DIRCONFIG, "sdf.sdf"), joinpath(DIRCONFIG, "xlogp.txt")]))
    fs = readlines(joinpath(DIRCONFIG, "xlogp.txt"))
    x = map(fs) do f
        parse(Float64, match(r"\d+\.\d+$", f).match)
    end
    length(x) == 1 ? first(x) : x
end

include("poly.jl")

end
