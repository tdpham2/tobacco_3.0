import numpy as np
import networkx as nx
import re
import os
from .ciftemplate2graph import isvert

# MODIFIED 2026-07-07: template read + check-file write go through the I/O seam.
from .cif_io import SOURCE, SINK

def omega2coords(start, TG, sc_omega_plus, uc_params, num_vertices, template, g, CHECK):

	sc_a,sc_b,sc_c,sc_alpha,sc_beta,sc_gamma = uc_params

	# MODIFIED 2026-07-07: networkx 3.5+ changed nx.shortest_path(G) with no
	# source/target from returning a dict to returning a generator of
	# (source, path_dict) pairs. Wrap in dict(...) to restore the
	# {source: {target: path}} structure indexed below. Backward-compatible
	# (dict() of the old dict is a harmless copy).
	shortest_path_dict = dict(nx.shortest_path(TG))
	SN = sorted(TG.nodes(), key = lambda x : int(re.sub('[A-Za-z]','',x)))
	sequential_paths = [(SN[i],SN[i+1]) for i in range(num_vertices) if i+1 < num_vertices]
	start = np.asarray(start)

	cnd = nx.get_node_attributes(TG, 'cifname')
	coords = [[sequential_paths[0][0], cnd[sequential_paths[0][0]], start, [(e[2]['index'],e[2]['pd'],e[2]['cifname']) for e in TG.edges(data=True) if sequential_paths[0][0] in e]]]
	coords_append = coords.append
	already_placed = [sequential_paths[0][0]]
	already_placed_append = already_placed.append

	for st in sequential_paths:

		path = shortest_path_dict[st[0]][st[1]]
		lp = len(path)
		traverse = [(path[i],path[i+1]) for i in range(lp) if i+1 < lp]

		for e0 in traverse:

			s,e = e0
			edict = TG[s][e]
			key = [k for k in edict][0]
			ind = key[0]
			positive_direction = edict[key]['pd']

			if (s,e) == positive_direction:
				direction = 1
			elif (e,s) == positive_direction:
				direction = -1
			else:
				raise ValueError('Error in defining an edge traversal in omega_to_coords.py')
			start = start + direction * sc_omega_plus[ind - 1]

			if e0[1] not in already_placed:
				coords_append([e0[1], cnd[e0[1]], start, [(e[2]['index'], e[2]['pd'],e[2]['cifname']) for e in TG.edges(data=True) if e0[1] in e]])
				already_placed_append(e0[1])
	
	norm_coords = []
	norm_coords_append = norm_coords.append
	for line in coords:
		vec = []
		vec_append = vec.append
		v = line[0]
		for dim in line[2]:
			if dim < 0.0:
				while dim < 0:
					dim = dim + 1.0
			elif dim >= 1.0:
				while dim >= 1.0:
					dim = dim - 1.0
			vec_append(dim)
		norm_coords_append([line[0],line[1],vec,line[3]])

	norm_coords = sorted(norm_coords, key = lambda x : int(re.sub('[A-Za-z]','',x[0])))

	if CHECK:

		tcif = SOURCE.read_lines('templates', template)

		cname = str(g) + '_check_scaled_' + template
		lines = []
		for line in tcif:
			s = line.split()
			if not isvert(s):
				if '_cell_length_a' in line:
					lines.append('_cell_length_a   ' + str(sc_a))
				elif '_cell_length_b' in line:
					lines.append('_cell_length_b   ' + str(sc_b))
				elif '_cell_length_c' in line:
					lines.append('_cell_length_c   ' + str(sc_c))
				elif '_cell_angle_alpha' in line:
					lines.append('_cell_angle_alpha   ' + str(sc_alpha))
				elif '_cell_angle_beta' in line:
					lines.append('_cell_angle_beta   ' + str(sc_beta))
				elif '_cell_angle_gamma' in line:
					lines.append('_cell_angle_gamma   ' + str(sc_gamma))
				else:
					lines.append(line)
			else:
				for n in norm_coords:
					name = re.sub('[0-9]','',n[0])
					v = n[2]
					lines.append('{:>5}{:>5}{:>20}{:>20}{:>20}{:>12}{:>8}{:>8}'.format(n[0],name,v[0],v[1],v[2],'0.00000','Uiso','1.00'))
				break

		SINK.write('check_cifs', cname, '\n'.join(lines) + '\n')

	return norm_coords
