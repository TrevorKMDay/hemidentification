import subprocess

surfice = "/Applications/Surfice/surfice.app/Contents/MacOS/surfice"
lh = "BrainMesh_ICBM152.lh.mz3"

home = "~/MyDrive/Projects/hemisphere_fingerprinting/code/enrichment/ver2"

mesh_opacity = 0.75
nodes = "enrichment_result.node"
edges = "enrichment_abs_result.edge"

import_cmd = "import gl"

# Set up mesh
load_mesh = f"gl.meshload(\"{lh}\")"
make_mesh_transparent = f"gl.shaderxray({mesh_opacity}, 0.3)"

# Set up nodes

# If using raw degree:
# node_size = 0.7

# If using sqrt(degree):
node_size = 3

load_nodes = f"gl.nodeload(\"{home}/{nodes}\")"
node_size = f"gl.nodesize({node_size}, 1)"

# Set up edges
load_edges = f"gl.edgeload(\"{home}/{edges}\")"

cmd = "\n".join([import_cmd, load_mesh, make_mesh_transparent,
                 load_nodes, node_size, load_edges])

subprocess.call([surfice, '-S', cmd])




