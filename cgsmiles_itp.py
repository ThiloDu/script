from fast_forward.itp_parser_sub import read_itp
import cgsmiles


from vermouth.gmx.itp import write_molecule_itp
from vermouth.file_writer import DeferredFileWriter, deferred_open
from vermouth.forcefield import ForceField

from .cgsmiles_coordinates import generate_CG_gro

def clean_cg_graph(cg_graph):
	for n, data in cg_graph.nodes(data=True):
		if data["fragname"][-1].isupper() and data["fragname"][-1] != "U": # remove trailing letters from fragname
			data["fragname"] = data["fragname"][:-1]
		# add property atype = fragname
		data["atype"] = data["fragname"]
		data["atomname"] = data["n"]

def change_atype(cg_graph, ff, molname):
	comments = {}
	for node, d in ff.blocks[molname].nodes(data=True):
		cg_node = next((n for n, attrs in cg_graph.nodes(data=True) if attrs["atomname"] == d["atomname"]), None)
		if cg_node is None:
			raise ValueError("No matching node found in cg_graph for node {} in ff.blocks".format(node))
		if d['atype'] != cg_graph.nodes[cg_node]["atype"]:
			comments[node] = f"changed from {cg_graph.nodes[cg_node]['atype']} to {d['atype']}"
			d['atype'] = cg_graph.nodes[cg_node]["atype"]
	return comments
		
def itp_writer(molname, block, cgsmiles_string=None, out_path='.'):
	'''
	adapted from fast_forward

	'''

	if cgsmiles_string is not None:
		header = ['This file was generated using the CGSmiles string:',
				cgsmiles_string, '\n',
				]

	mol_out = block.to_molecule()

	mol_out.meta['molname'] = molname
	mol_out.nodes[0]['comment'] = 'comment'
	
	with deferred_open(f'{out_path}/{molname}.itp', 'w') as fout:
		write_molecule_itp(mol_out, fout, moltype=molname, header=header)
		
def add_comments(comments, itp_path):
	with open(itp_path, 'r') as f:
		lines = f.readlines()

	for i, line in enumerate(lines):
		if line.startswith('[ atoms ]'):
			start=i
		if line.startswith('[ bonds ]'):
			end=i
			break

	new_lines = lines[:start+1]
	for i, line in enumerate(lines[start+1:end]):
		if line.startswith('['):
			break
		if line.strip() and line.strip()[0].isdigit():
			node_num = int(line.strip().split()[0])
			if node_num in comments:
				line = line.split('\n')[0] + f" ; {comments[node_num]}\n"
		new_lines.append(line)
	new_lines.extend(lines[end:])
	with open(itp_path, 'w') as f:
		f.writelines(new_lines)
	

def generate_itp_gro(molname, cg_graph, cgs_string, outname=None, in_path='.', out_path='.'):
	itp_path = '/mnt/plutus/tduve/projects/CG_Photoswitches/itps'

	clean_cg_graph(cg_graph)

	with open(f'{itp_path}/all_{molname[1:3]}.itp') as f:
		lines = f.readlines()

	ff = ForceField("dummy")
	read_itp(lines, ff)

	comments = change_atype(cg_graph, ff, molname)
	outname = outname if outname else molname

	itp_writer(outname, ff.blocks[molname], cgs_string, out_path)

	DeferredFileWriter().write()

	add_comments(comments, f'{out_path}/{outname}.itp')
	generate_CG_gro(cgs_string, outname, path=out_path)