using NESSie
using NESSie.Format

abstract type MeshType end
struct Nodes   <: MeshType end
struct Surface <: MeshType end
struct Volume  <: MeshType end

const formats = Dict{String, String}(
    "hmo"  =>  "hmo",
    "m"    =>  "mcsf",
    "mcsf" =>  "mcsf",
    ""     =>  "msms",
    "obj"  =>  "obj",
    "off"  =>  "off",
    "stl"  =>  "stl"
)

const fin = Dict{String, Tuple{DataType, Function, String}}(
    "hmo"   =>  (Surface, readhmo,  "HyperMesh/.hmo"),
    "mcsf"  =>  (Volume,  readmcsf, "GAMer/.m (deprecated)"),
    "msms"  =>  (Surface, readmsms, "MSMS/.{face,vert}"),
    "obj"   =>  (Surface, readobj,  "Wavefront OBJ/.obj"),
    "off"   =>  (Surface, readoff,  "GAMer/.off"),
    "stl"   =>  (Surface, readstl,  "STL/.stl")
)

const fout = Dict{String, Tuple{DataType, Function, String}}(
    "nodes.json"    =>  (Nodes,   writexml3d_json, "XML3D/.json (deprecated)"),
    "nodes.xml"     =>  (Nodes,   writexml3d_xml,  "XML3D/.xml (deprecated)"),
    "surface.hmo"   =>  (Surface, writehmo,        "HyperMesh/.hmo"),
    "surface.json"  =>  (Surface, writexml3d_json, "XML3D/.json (deprecated)"),
    "surface.obj"   =>  (Surface, writeobj,        "Wavefront OBJ/.obj"),
    "surface.off"   =>  (Surface, writeoff,        "GAMer/.off"),
    "surface.skel"  =>  (Surface, writeskel,       "SKEL/.skel (deprecated)"),
    "surface.stl"   =>  (Surface, writestl,        "STL/.stl"),
    "surface.vtp"   =>  (Surface, writevtk,        "VTK/.vtp"),
    "volume.skel"   =>  (Volume,  writeskel,       "SKEL/.skel (deprecated)"),
    "volume.vtu"    =>  (Volume,  writevtk,        "VTK/.vtu (deprecated)")
)

function fail(msg::AbstractString)
    println(stderr, "\e[1;31mError:\e[0m ", msg)
    println(stderr, "Run converter.jl without arguments for a list of supported formats.")
    exit(1)
end

iformat = ""; ifname = ""; oformat = ""; ofname = ""

if length(ARGS) == 3
    ifname  = ARGS[1]
    oformat = ARGS[2]
    ofname  = ARGS[3]
    spl = split(basename(ifname), ".")
    ext = length(spl) == 1 ? "" : lowercase(spl[end])
    haskey(formats, ext) ||
        fail("Cannot guess the input format from file extension \".$ext\". " *
             "Please specify the input format explicitly.")
    iformat = formats[ext]
elseif length(ARGS) == 4
    iformat = ARGS[1]
    ifname  = ARGS[2]
    oformat = ARGS[3]
    ofname  = ARGS[4]
else
    println("\n\e[1mNESSie.jl file format converter\e[0m")
    println("==================================\n")
    println("\e[1mUsage:\e[0m\n")
    println("\tconverter.jl [<format in>] <file in> <format out> <file out>\n")
    println("If not specified, the input format will be guessed by file extension.")
    println("Multi-file input, as provided by some file formats (e.g., MSMS), has")
    println("to be specified without file extension. For instance,")
    println("\n\tconverter.jl msms mymesh surface.vtp mymesh.vtp\n")
    println("will read the MSMS-generated surface mesh from both files mymesh.face")
    println("and mymesh.vert and convert it into the VTK PolyData format.")
    println("\n\e[1mAvailable input formats:\e[0m\n")
    for (format, (mesh, _, desc)) in sort(collect(fin), by=e->e[1])
        println("\t\e[1m$format\e[0m\t\t$mesh\t\t$desc")
    end
    println("\n\e[1mAvailable output formats:\e[0m\n")
    for (format, (mesh, _, desc)) in sort(collect(fout), by=e->e[1])
        println("\t\e[1m$format\e[0m\t$mesh\t\t$desc")
    end
    println()
    exit(1)
end

haskey(fin, iformat) || fail("Unknown input format \"$iformat\".")
haskey(fout, oformat) || fail("Unknown output format \"$oformat\".")

itype, reader = fin[iformat][1:2]
otype, writer = fout[oformat][1:2]
otype === Nodes || otype === itype ||
    fail("Output format \"$oformat\" requires a $otype mesh, " *
         "but input format \"$iformat\" provides a $itype mesh.")

model = reader(ifname)
writer(ofname, otype === Nodes ? model.nodes : model)
