'''Comparison of AutoMeKin reaction networks obtained at several levels of theory
(e.g. PM7, PM7//DFT, UMA, MACE), generalised from the compare_networks_<system>.py
scripts of the AutoMeKin-X LL paper (FA, Si2OH6, 2-pyrrolidone).

Each level is one FINAL_LL_<mol>/FINAL_HL_<mol> folder. Reactions (TS + path) are matched
between every pair of levels in two stages:
  Stage 1  topology: the two TSs have isomorphic molecular graphs and similar bond lengths
           (or a compatible fragmentation), and the whole path is isomorphic and of the same
           type (iso MIN<->MIN, diss MIN->PR, bipr PR<->PR).
  Stage 2  geometry: symmetry-corrected RMSD (spyrmsd, minimised over the mirror image) of the
           TS and of both ends. S-2 if the largest one is <= rmsd_thr, else S-1 (same
           topological reaction, different geometry). Optionally, fragment-wise matched TSs also
           need the same number of fragments and a similar inter-fragment distance for S-2.
A greedy 1:1 assignment keeps the best candidate for every TS.

Energies are Delta(E+ZPE) in kcal/mol relative to a reference minimum of each level (by
default its global minimum). Products are taken as stored in prod.db: for MLIP networks run
with the current AutoMeKin-X this is already the sum of the separated fragments.

Main entry points:
  Level(label, finaldir, ...)        settings of one level
  load_level(level)                  read its databases and RXNet files
  compare_levels(levels, ref)        run the whole comparison, returns a Comparison
  Comparison.write(outdir)           report, CSV tables and figures
  annotate_graph(G, comparison, lab) per-level energies and match tiers on a network graph,
                                     for the Visualizer
'''
import csv
import json
import glob
import os
import re
import sqlite3
import warnings
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import combinations, permutations

import networkx as nx
import numpy as np

import RXReader as arx

# Default thresholds (the values used in the paper analysis)
ADJ_SCALE = 1.3        # bond if d < ADJ_SCALE * (r_cov,i + r_cov,j)
RMSD_THR = 0.20        # Angstrom, S-2 threshold on the largest RMSD along the path
BOND_LEN_THR = 0.15    # relative bond-length change allowed for a 'standard' TS match
TS_ONLY_THR = 0.20     # Angstrom, "same TS geometry" threshold for sections [5]/[5b]
MIN_LABEL_THR = 0.25   # Angstrom, a minimum takes the reference numbering below this RMSD
FRAG_SEP_THR = 0.50    # Angstrom, max change of inter-fragment distance for S-2 'frag' pairs

# Covalent radii (Cordero et al., Dalton Trans. 2008, 2832; sp3 for C) and atomic numbers
COV_RADII = {'H': 0.31, 'He': 0.28, 'Li': 1.28, 'Be': 0.96, 'B': 0.84, 'C': 0.76, 'N': 0.71,
             'O': 0.66, 'F': 0.57, 'Ne': 0.58, 'Na': 1.66, 'Mg': 1.41, 'Al': 1.21, 'Si': 1.11,
             'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Ar': 1.06, 'K': 2.03, 'Ca': 1.76, 'Fe': 1.32,
             'Ni': 1.24, 'Cu': 1.32, 'Zn': 1.22, 'Ga': 1.22, 'Ge': 1.20, 'As': 1.19, 'Se': 1.20,
             'Br': 1.20, 'Kr': 1.16, 'I': 1.39}
ATOMIC_NUM = {'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
              'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'Ar': 18,
              'K': 19, 'Ca': 20, 'Fe': 26, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Ga': 31, 'Ge': 32,
              'As': 33, 'Se': 34, 'Br': 35, 'Kr': 36, 'I': 53}


# ════════════════════════════════════════════════════════════════════════════
# Molecules: geometry, molecular graph, RMSD
# ════════════════════════════════════════════════════════════════════════════

def parse_geom(geom_str):
	'''Symbols and coordinates (numpy array) from a geom field of the AutoMeKin databases.'''
	syms, coords = [], []
	for line in geom_str.strip().split('\n'):
		p = line.split()
		if len(p) < 4:
			continue
		syms.append(p[0].capitalize())
		coords.append([float(p[1]), float(p[2]), float(p[3])])
	return syms, np.array(coords)


def adjacency(syms, coords, adj_scale=ADJ_SCALE):
	unknown = sorted(set(syms) - set(COV_RADII))
	if unknown:
		raise KeyError("No covalent radius for element(s) %s: add them to RXCompare.COV_RADII" % unknown)
	r = np.array([COV_RADII[s] for s in syms])
	d = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
	am = (d < adj_scale * (r[:, None] + r[None, :])).astype(int)
	np.fill_diagonal(am, 0)
	return am


def _graph(syms, adj):
	G = nx.Graph()
	for i, s in enumerate(syms):
		G.add_node(i, element=s)
	ii, jj = np.nonzero(np.triu(adj, 1))
	G.add_edges_from(zip(ii.tolist(), jj.tolist()))
	return G


def make_mol(syms, coords):
	'''Molecule dictionary: symbols, coordinates, atomic numbers, adjacency and nx graph.'''
	adj = adjacency(syms, coords)
	return {'symbols': syms, 'coords': coords,
			'atomic_nums': np.array([ATOMIC_NUM[s] for s in syms]),
			'adj': adj, '_nx': _graph(syms, adj)}


def _symmrmsd(c1, c2, m1, m2):
	from spyrmsd import rmsd as spy
	from spyrmsd.exceptions import NonIsomorphicGraphs
	with warnings.catch_warnings():
		warnings.simplefilter('ignore')
		try:
			return float(spy.symmrmsd(c1, c2, m1['atomic_nums'], m2['atomic_nums'],
									  m1['adj'], m2['adj'], center=True, minimize=True))
		except (NonIsomorphicGraphs, AssertionError, ValueError):
			return float('inf')


def symmrmsd(m1, m2):
	'''Symmetry-corrected RMSD, minimised over the mirror image of m1: Kabsch only allows proper
	rotations, so two enantiomeric TSs (same reaction, same energy) would otherwise show a
	spurious RMSD of several tenths of an Angstrom.'''
	mirror = m1['coords'] * np.array([1., 1., -1.])
	return min(_symmrmsd(m1['coords'], m2['coords'], m1, m2),
			   _symmrmsd(mirror, m2['coords'], m1, m2))


def _node_match(a, b):
	return a['element'] == b['element']


def graphs_isomorphic(m1, m2):
	if sorted(m1['symbols']) != sorted(m2['symbols']):
		return False
	return nx.is_isomorphic(m1['_nx'], m2['_nx'], node_match=_node_match)


def frags_isomorphic(f1, f2):
	if len(f1) != len(f2):
		return False
	return any(all(graphs_isomorphic(f1[i], f2[p[i]]) for i in range(len(f1)))
			   for p in permutations(range(len(f2))))


def split_mol(mol):
	'''List of fragments (connected components of the molecular graph), cached in the molecule.'''
	if '_frags' not in mol:
		frags = []
		for comp in nx.connected_components(mol['_nx']):
			idx = sorted(comp)
			frags.append(make_mol([mol['symbols'][i] for i in idx], mol['coords'][idx]))
		mol['_frags'] = frags
	return mol['_frags']


def _split_at_bond(mol, bi, bj):
	G = mol['_nx'].copy()
	G.remove_edge(bi, bj)
	if nx.is_connected(G):
		return None
	return [make_mol([mol['symbols'][i] for i in sorted(c)], mol['coords'][sorted(c)])
			for c in nx.connected_components(G)]


def _frag_rmsd_matched(f1, f2):
	best = float('inf')
	if len(f1) != len(f2):
		return best
	for p in permutations(range(len(f2))):
		if all(graphs_isomorphic(f1[i], f2[p[i]]) for i in range(len(f1))):
			best = min(best, max(symmrmsd(f1[i], f2[p[i]]) if len(f1[i]['symbols']) > 1 else 0.0
								 for i in range(len(f1))))
	return best


def _frag_candidates(m1, m2):
	f1, f2 = split_mol(m1), split_mol(m2)
	if len(f1) == len(f2):
		return [(f1, f2)] if frags_isomorphic(f1, f2) else []
	if abs(len(f1) - len(f2)) != 1:
		return []
	conn, target = (m1, f2) if len(f1) < len(f2) else (m2, f1)
	out = []
	for i, j in conn['_nx'].edges():
		cand = _split_at_bond(conn, i, j)
		if cand and len(cand) == len(target) and frags_isomorphic(target, cand):
			out.append((target, cand))
	return out


def frags_topology_compatible(m1, m2):
	return bool(_frag_candidates(m1, m2))


def symmrmsd_fragmented(m1, m2):
	c = _frag_candidates(m1, m2)
	return _frag_rmsd_matched(*c[0]) if c else float('inf')


def bond_lengths_ok(m1, m2, thr=BOND_LEN_THR):
	gm = nx.algorithms.isomorphism.GraphMatcher(m1['_nx'], m2['_nx'], node_match=_node_match)
	for mp in gm.isomorphisms_iter():
		ok = True
		for i, j in m1['_nx'].edges():
			d1 = np.linalg.norm(m1['coords'][i] - m1['coords'][j])
			d2 = np.linalg.norm(m2['coords'][mp[i]] - m2['coords'][mp[j]])
			if abs(d1 - d2) / d1 > thr:
				ok = False
				break
		if ok:
			return True
	return False


def frag_sep(m):
	'''Shortest interatomic distance between two different fragments (0 for one fragment).'''
	comps = list(nx.connected_components(m['_nx']))
	if len(comps) < 2:
		return 0.0
	return min(np.linalg.norm(m['coords'][a] - m['coords'][b])
			   for x, y in combinations(comps, 2) for a in x for b in y)


def _list_sep(frags):
	'''Shortest interatomic distance between two fragments of a list of fragment molecules.'''
	if len(frags) < 2:
		return 0.0
	return min(float(np.min(np.linalg.norm(f['coords'][:, None, :] - g['coords'][None, :, :], axis=2)))
			   for f, g in combinations(frags, 2))


def _cut_bond_change(conn, sep, max_maps=2000):
	'''Smallest change of the length of the bond cut in the connected TS 'conn' that reproduces
	the fragments of 'sep', measured on the same atom pair of 'sep' (whole-graph isomorphism after
	the cut, so the atoms are mapped and not just the closest contact). inf if no cut works.'''
	best = float('inf')
	for i, j in list(conn['_nx'].edges()):
		G = conn['_nx'].copy()
		G.remove_edge(i, j)
		if nx.is_connected(G):
			continue
		d1 = np.linalg.norm(conn['coords'][i] - conn['coords'][j])
		gm = nx.algorithms.isomorphism.GraphMatcher(G, sep['_nx'], node_match=_node_match)
		for n, mp in enumerate(gm.isomorphisms_iter()):
			if n >= max_maps:
				break
			best = min(best, abs(d1 - np.linalg.norm(sep['coords'][mp[i]] - sep['coords'][mp[j]])))
	return best


def frag_sep_change(m1, m2):
	'''Change of the inter-fragment distance between two TSs matched fragment-wise.
	- Same number of fragments: change of the closest inter-fragment contact.
	- One TS connected, the other split: change of the length of the cut bond, measured on the
	  same (mapped) atom pair. A bond that only crosses the bonding cutoff in one of them (same
	  geometry, RMSD ~0) gives ~0, a dative contact at 2.1 A against fragments at 3.5 A (Si2OH6
	  HL TS5 / UMA TS83) gives ~1.4 A, and an S-C bond of 1.81 A against an S atom 2.62 A away
	  (C3H3S UMA-M TS5 / UMA-S TS163) gives 0.81 A, which the closest contact alone (a non-bonded
	  S...H at 2.02 A against 1.81 A) would hide.
	inf if they are not fragment-compatible.'''
	n1, n2 = nx.number_connected_components(m1['_nx']), nx.number_connected_components(m2['_nx'])
	if n1 == n2:
		best = float('inf')
		for f1, f2 in _frag_candidates(m1, m2):
			best = min(best, abs(_list_sep(f1) - _list_sep(f2)))
		return best
	if abs(n1 - n2) != 1:
		return float('inf')
	return _cut_bond_change(m1, m2) if n1 < n2 else _cut_bond_change(m2, m1)


def normalize_formula(f):
	return frozenset(x.strip() for x in f.replace(' ', '').split('+'))


def canon_formula(f):
	return ' + '.join(sorted(x.strip() for x in f.split('+')))


def _elem_key(e):
	'''Hill order for the two atoms of a bond label: C, H, then alphabetical.'''
	return (0, e) if e == 'C' else (1, e) if e == 'H' else (2, e)


def graph_sig(m):
	'''Bond-graph signature of a species, e.g. "CH-CO-CO-OH" (HCOOH) or "CO | HO-HO" (CO + H2O).
	Fragments are separated by " | ", larger first; a bare atom is written as its symbol.'''
	out = []
	for f in split_mol(m):
		bonds = sorted(''.join(sorted((f['symbols'][a], f['symbols'][b]), key=_elem_key))
					   for a, b in f['_nx'].edges())
		out.append('-'.join(bonds) or f['symbols'][0])
	return ' | '.join(sorted(out, key=lambda x: (-len(x), x)))


def graph_hash(m):
	'''Isomer-specific hash of the molecular graph (Weisfeiler-Lehman, element labels), one per
	fragment, sorted and joined by "/". graph_sig() only lists the bonds, so isomers with the same
	bond types (e.g. H2CCCS and HCCCHS) share it; species_key() combines both.'''
	out = []
	for f in split_mol(m):
		G = f['_nx'].copy()
		nx.set_node_attributes(G, {i: f['symbols'][i] for i in G}, 'el')
		out.append(nx.weisfeiler_lehman_graph_hash(G, node_attr='el', iterations=4)[:10])
	return '/'.join(sorted(out))


def species_key(m):
	'''Key of a species (minimum or set of fragments) that tells isomers apart:
	normalized bond-graph signature + " #" + graph_hash().'''
	return _norm_sig(graph_sig(m)) + ' #' + graph_hash(m)


# hydrides written with H first (H2O, HCl), others with H last (CH4, NH3, OH)
_H_FIRST = {'F', 'Cl', 'Br', 'I'}
_H_FIRST_IF_2 = {'O', 'S', 'Se', 'Te'}


def _hstr(n):
	return '' if n == 0 else 'H' if n == 1 else 'H%d' % n


def _frag_name(syms, G):
	'''Condensed connectivity formula of one fragment (connected graph G, nodes = atom indices),
	e.g. HOCHO (HCOOH), HCO, COH, H2COO, HOOH; branches in parentheses, c- for a ring.'''
	heavy = [i for i in G if syms[i] != 'H']
	if not heavy:
		n = len(G)
		return 'H' if n == 1 else 'H%d' % n
	nh = {i: 0 for i in heavy}
	for i in G:
		if syms[i] == 'H':
			hn = [j for j in G[i] if syms[j] != 'H']
			if hn:
				nh[min(hn)] += 1
	H = G.subgraph(heavy)
	tok = lambda i: syms[i] + _hstr(nh[i])                     # CH2, OH
	first = lambda i: _hstr(nh[i]) + syms[i]                   # H2C, HO
	if len(heavy) == 1:
		i = heavy[0]
		x, n = syms[i], nh[i]
		return first(i) if (x in _H_FIRST and n) or (x in _H_FIRST_IF_2 and n >= 2) else tok(i)
	ring = nx.cycle_basis(H)
	if not ring and not any(nh.values()):
		hub = [i for i in heavy if H.degree(i) == len(heavy) - 1]
		if len(hub) == 1 and len(heavy) > 2:                    # XYn without H: CO2, SO3
			c = hub[0]
			rest = sorted(syms[j] for j in heavy if j != c)
			if len(set(rest)) == 1:
				return syms[c] + rest[0] + str(len(rest))
	mid = lambda i: syms[i] + ('' if nh[i] == 0 else '(%s)' % _hstr(nh[i])) if syms[i] not in ('C', 'Si', 'Ge') else tok(i)
	pref = lambda i: (syms[i] != 'C', nh[i] == 0)            # start at C, then at an atom with H

	def branch(i, parent, seen):
		out = tok(i)
		for j in sorted(H[i], key=lambda j: (syms[j], j)):
			if j != parent and j not in seen:
				seen.add(j)
				out += '(' + branch(j, i, seen) + ')'
		return out

	def write(chain, seen, prefix=''):
		parts = []
		for k, i in enumerate(chain):
			t = first(i) if k == 0 else tok(i) if k == len(chain) - 1 and not prefix else mid(i)
			for j in sorted(H[i], key=lambda j: (syms[j], j)):
				if j not in seen:
					seen.add(j)
					t += '(' + branch(j, i, seen) + ')'
			parts.append(t)
		return prefix + ''.join(parts)

	cands = []
	if ring:
		cyc = max(ring, key=len)
		for st in cyc:                                          # every start and direction of the ring
			k = cyc.index(st)
			for d in (1, -1):
				chain = [cyc[(k + d * m) % len(cyc)] for m in range(len(cyc))]
				cands.append((pref(st), write(chain, set(chain), 'c-')))
	else:
		ends = [i for i in heavy if H.degree(i) <= 1]
		for a in ends:                                          # longest chain from each end
			lengths = nx.single_source_shortest_path(H, a)
			far = max(lengths.values(), key=len)
			cands.append((pref(a), write(far, set(far))))
	return min(cands)[1]


def species_name(m):
	'''Readable name of a molecule or of a set of fragments from its molecular graph, e.g.
	"HOCHO", "HCO + OH", "CO + H2O": condensed connectivity formula of each fragment, larger
	fragments first. Works for any system (no table of names needed).'''
	syms, G = m['symbols'], m['_nx']
	frags = [_frag_name(syms, G.subgraph(c)) for c in nx.connected_components(G)]
	size = lambda f: -sum(1 for c in f if c.isupper() and c != 'H')
	return ' + '.join(sorted(frags, key=lambda f: (size(f), f)))


def _norm_sig(sig):
	fr = ['-'.join(sorted(''.join(sorted(re.findall(r'[A-Z][a-z]?', b), key=_elem_key))
						  for b in f.split('-'))) for f in sig.split(' | ')]
	return ' | '.join(sorted(fr, key=lambda x: (-len(x), x)))


# ════════════════════════════════════════════════════════════════════════════
# Reading one level
# ════════════════════════════════════════════════════════════════════════════

@dataclass
class Level:
	'''Settings for one level of theory.
	- label. Short name used in the report (e.g. "PM7//DFT", "UMA").
	- finaldir. FINAL_LL_<mol> or FINAL_HL_<mol> folder.
	- tsdir. Optional tsdirLL_<mol>/tsdirHL_<mol> folder (KMC flux per TS, PM7 -> HL refinement).
	- units. "kcal/mol" or "hartree" for the energy field of the databases; None = guess from the
	  folder name (FINAL_HL_* hartree, FINAL_LL_* kcal/mol), as RXReader.RX_builder() does.
	- ref. Reference minimum ("MIN3" or 3); None = the global minimum of the level.'''
	label: str
	finaldir: str
	tsdir: str = None
	units: str = None
	ref: object = None
	data: dict = field(default=None, repr=False)


def guess_units(finaldir):
	return "kcal/mol" if arx.is_low_level_dir(finaldir) else "hartree"


def _read_conn(path):
	'''TS index -> CONN/DISCONN from an RXNet.cg-type file (empty dict if missing).'''
	out = {}
	if not os.path.isfile(path):
		return out
	for line in open(path):
		p = line.split()
		if p and p[0].isdigit() and p[-1] in ('CONN', 'DISCONN'):
			out[int(p[0])] = p[-1]
	return out


def _rxnet_entries(finaldir, rxnfile):
	'''TS index -> reaction dict, read through RXReader.RX_parser() (handles old and new
	RXNet formats). Keeps DISCONN entries and self-loops.'''
	if not os.path.isfile(os.path.join(finaldir, rxnfile)):
		return {}
	tags, indices = arx.RX_parser(finaldir, rxnfile=rxnfile, check_connection=False)
	out = {}
	for (_, t1, t2), (ts, i1, i2) in zip(tags, indices):
		if t1 == 'MIN' and t2 == 'MIN':
			out[ts] = {'type': 'iso', 'min_L': i1, 'min_R': i2}
		elif t1 == 'PR' and t2 == 'PR':
			out[ts] = {'type': 'bipr', 'pr_L': i1, 'pr_R': i2}
		elif t1 == 'MIN':
			out[ts] = {'type': 'diss', 'min_src': i1, 'pr_id': i2}
		else:
			out[ts] = {'type': 'diss', 'min_src': i2, 'pr_id': i1}
	return out


def load_level(level):
	'''Read min.db, ts.db, prod.db and the RXNet files of a level. Stores and returns a dict with
	tss, mins, prods (molecule dicts with energies), gmin (reference MIN index), ref_e,
	barrless, conf (conformer groups) and rxnet.'''
	F = level.finaldir
	units = level.units or guess_units(F)
	u = arx.hartree_kcal if units == 'hartree' else 1.0
	rxnet = _rxnet_entries(F, 'RXNet')
	conn = _read_conn(os.path.join(F, 'RXNet.cg'))
	rel = set(_rxnet_entries(F, 'RXNet.rel'))
	bl = _rxnet_entries(F, 'RXNet.barrless')

	def rows(db, table, extra=''):
		con = sqlite3.connect('file:%s?mode=ro' % os.path.join(F, db), uri=True)
		r = list(con.execute('SELECT id,energy,zpe,geom,freq,name%s FROM %s' % (extra, table)))
		con.close()
		return r

	mins = {}
	for mid, e, z, g, fq, nm in rows('min.db', 'min'):
		mol = make_mol(*parse_geom(g))
		mol.update(e_tot=e * u + z, zpe=z, freqs=[float(x) for x in fq.split()], name=nm)
		mins[mid] = mol
	if not mins:
		raise ValueError("%s: min.db has no minima" % F)
	if level.ref is None:
		gmin = min(mins, key=lambda k: mins[k]['e_tot'])
	else:
		gmin = int(str(level.ref).upper().replace('MIN', ''))
		if gmin not in mins:
			raise KeyError("%s: reference MIN%d not in min.db" % (level.label, gmin))
	ref = mins[gmin]['e_tot']
	for m in mins.values():
		m['de'] = m['e_tot'] - ref

	prods = {}
	for pid, e, z, g, fq, nm, fo in rows('prod.db', 'prod', ',formula'):
		mol = make_mol(*parse_geom(g))
		mol.update(e_tot=e * u + z, de=e * u + z - ref, zpe=z, formula=fo,
				   formula_set=normalize_formula(fo), name=nm)
		prods[pid] = mol

	tss = {}
	for tid, e, z, g, fq, nm in rows('ts.db', 'ts'):
		if tid not in rxnet:
			continue
		mol = make_mol(*parse_geom(g))
		mol.update(rxnet[tid])
		allf = [float(x) for x in fq.split()]
		mol.update(e_tot=e * u + z, de=e * u + z - ref, zpe=z, imag=allf[0], freqs=allf, name=nm,
				   conn=conn.get(tid, ''), relevant=tid in rel)
		if mol['type'] == 'diss':
			mol['formula'] = prods[mol['pr_id']]['formula']
			mol['fwd'] = mol['de'] - mins[mol['min_src']]['de']
			mol['rev'] = mol['de'] - prods[mol['pr_id']]['de']
			mol['rxn'] = prods[mol['pr_id']]['de'] - mins[mol['min_src']]['de']
		elif mol['type'] == 'iso':
			mol['fwd'] = mol['de'] - mins[mol['min_L']]['de']
			mol['rev'] = mol['de'] - mins[mol['min_R']]['de']
			mol['rxn'] = mins[mol['min_R']]['de'] - mins[mol['min_L']]['de']
		else:
			mol['formula_L'] = prods[mol['pr_L']]['formula']
			mol['formula_R'] = prods[mol['pr_R']]['formula']
			mol['fwd'] = mol['de'] - prods[mol['pr_L']]['de']
			mol['rev'] = mol['de'] - prods[mol['pr_R']]['de']
			mol['rxn'] = prods[mol['pr_R']]['de'] - prods[mol['pr_L']]['de']
		tss[tid] = mol

	def conf_groups(name):
		'''Conformer groups listed by AutoMeKin at the end of MINinfo / TSinfo.'''
		path = os.path.join(F, name)
		if not os.path.isfile(path):
			return []
		txt = open(path).read().split('Conformational isomers are listed in the same line:')
		if len(txt) < 2:
			return []
		return [list(map(int, l.split())) for l in txt[1].strip().splitlines()
				if l.strip() and all(x.isdigit() for x in l.split())]
	conf = conf_groups('MINinfo')
	tsconf = conf_groups('TSinfo')

	level.data = {'tss': tss, 'mins': mins, 'prods': prods, 'gmin': gmin, 'ref_e': ref,
				  'units': units, 'barrless': bl, 'conf': conf, 'tsconf': tsconf, 'rxnet': rxnet}
	return level.data


# ════════════════════════════════════════════════════════════════════════════
# Matching (Stage 1 topology + Stage 2 path RMSD)
# ════════════════════════════════════════════════════════════════════════════

def ts_topo(a, b):
	'''Stage-1 test on the TSs alone: ('standard'|'bondlen'|'frag'|None, reason).'''
	if graphs_isomorphic(a, b):
		return ('standard' if bond_lengths_ok(a, b) else 'bondlen'), None
	if nx.number_connected_components(a['_nx']) == 1 and nx.number_connected_components(b['_nx']) == 1:
		return None, 'different_topology'
	return ('frag' if frags_topology_compatible(a, b) else None), 'different_fragment_topology'


def path_topo(a, b, A, B):
	'''Stage-1 test on the path: list of (kind, end_in_A, end_in_B) or None.'''
	if a['type'] != b['type']:
		return None
	if a['type'] == 'iso':
		def ok(ri, ci):
			return graphs_isomorphic(A['mins'][ri], B['mins'][ci])
		if ok(a['min_L'], b['min_L']) and ok(a['min_R'], b['min_R']):
			return [('min', a['min_L'], b['min_L']), ('min', a['min_R'], b['min_R'])]
		if ok(a['min_L'], b['min_R']) and ok(a['min_R'], b['min_L']):
			return [('min', a['min_L'], b['min_R']), ('min', a['min_R'], b['min_L'])]
		return None
	if a['type'] == 'diss':
		if not graphs_isomorphic(A['mins'][a['min_src']], B['mins'][b['min_src']]):
			return None
		if normalize_formula(a['formula']) != normalize_formula(b['formula']):
			return None
		if not frags_isomorphic(split_mol(A['prods'][a['pr_id']]), split_mol(B['prods'][b['pr_id']])):
			return None
		return [('min', a['min_src'], b['min_src']), ('pr', a['pr_id'], b['pr_id'])]
	for cl, cr in [(b['pr_L'], b['pr_R']), (b['pr_R'], b['pr_L'])]:
		if (frags_isomorphic(split_mol(A['prods'][a['pr_L']]), split_mol(B['prods'][cl])) and
				frags_isomorphic(split_mol(A['prods'][a['pr_R']]), split_mol(B['prods'][cr]))):
			return [('pr', a['pr_L'], cl), ('pr', a['pr_R'], cr)]
	return None


def ep_rmsd(kind, i, j, A, B):
	if kind == 'min':
		return symmrmsd(A['mins'][i], B['mins'][j])
	return _frag_rmsd_matched(split_mol(A['prods'][i]), split_mol(B['prods'][j]))


def match_levels(A, B, rmsd_thr=RMSD_THR, frag_sep_thr=FRAG_SEP_THR):
	'''Match the TSs of level data A against B. Returns
	- pairs: list of dicts a, b (TS indices), meth, rmsd (per structure), rmax, path, tier,
	  demoted (S-2 by RMSD but S-1 by the fragment-separation filter);
	- unmatched: TS of A -> reason;
	- ts_only: TS of A -> (closest TS of B with an isomorphic graph, RMSD of the TS alone).
	frag_sep_thr=None switches off the fragment-separation filter (as in the FA script).'''
	cands, reasons_by_a, ts_only = [], defaultdict(set), {}
	for ia, a in A['tss'].items():
		for ib, b in B['tss'].items():
			meth, why = ts_topo(a, b)
			if meth is None:
				reasons_by_a[ia].add(why)
				continue
			r_ts = symmrmsd(a, b) if meth in ('standard', 'bondlen') else symmrmsd_fragmented(a, b)
			if meth in ('standard', 'bondlen') and (ia not in ts_only or r_ts < ts_only[ia][1]):
				ts_only[ia] = (ib, r_ts)
			if meth == 'bondlen':
				reasons_by_a[ia].add('different_bond_lengths')
				continue
			path = path_topo(a, b, A, B)
			if path is None:
				reasons_by_a[ia].add('different_path')
				continue
			rm = {'ts': r_ts}
			for k, (kind, i, j) in enumerate(path):
				rm['ep%d' % k] = ep_rmsd(kind, i, j, A, B)
			# The fragment-wise RMSD ignores how far apart the fragments are (Si2OH6: a dative
			# Si<-O TS at 2.1 A and one with the fragments at 3.5 A gave 0.05 A)
			sep_ok = True
			if meth == 'frag' and frag_sep_thr is not None:
				sep_ok = frag_sep_change(a, b) <= frag_sep_thr
			cands.append({'a': ia, 'b': ib, 'meth': meth, 'rmsd': rm, 'rmax': max(rm.values()),
						  'path': path, 'sep_ok': sep_ok})

	cands.sort(key=lambda c: (c['rmax'] > rmsd_thr or not c['sep_ok'], c['meth'] != 'standard', c['rmax']))
	used_a, used_b, pairs = set(), set(), []
	for c in cands:
		if c['a'] in used_a or c['b'] in used_b:
			continue
		by_rmsd = bool(np.isfinite(c['rmax']) and c['rmax'] <= rmsd_thr)
		c['tier'] = 1 if by_rmsd and c['sep_ok'] else 2
		c['demoted'] = by_rmsd and not c['sep_ok']
		pairs.append(c)
		used_a.add(c['a'])
		used_b.add(c['b'])

	unmatched = {}
	for ia in A['tss']:
		if ia in used_a:
			continue
		rs = reasons_by_a.get(ia, set())
		if any(c['a'] == ia for c in cands):
			unmatched[ia] = 'duplicate (1:1 taken)'
		elif 'different_path' in rs:
			unmatched[ia] = 'different_path'
		elif 'different_bond_lengths' in rs:
			unmatched[ia] = 'different_bond_lengths'
		elif 'different_fragment_topology' in rs:
			unmatched[ia] = 'different_fragment_topology'
		else:
			unmatched[ia] = 'different_topology'
	return pairs, unmatched, ts_only


def match_species(A, B, kind):
	'''Closest species of B for every MIN ('min') or PR ('pr') of A: index -> (index_B, RMSD).'''
	sa, sb = (A['mins'], B['mins']) if kind == 'min' else (A['prods'], B['prods'])
	out = {}
	for ia, a in sa.items():
		best = (None, float('inf'))
		for ib, b in sb.items():
			if kind == 'min':
				if not graphs_isomorphic(a, b):
					continue
				r = symmrmsd(a, b)
			else:
				if a['formula_set'] != b['formula_set']:
					continue
				fa, fb = split_mol(a), split_mol(b)
				if not frags_isomorphic(fa, fb):
					continue
				r = _frag_rmsd_matched(fa, fb)
			if r < best[1]:
				best = (ib, r)
		if best[0] is not None:
			out[ia] = best
	return out


# ════════════════════════════════════════════════════════════════════════════
# Kinetics (AutoMeKin KMC) and exploration convergence
# ════════════════════════════════════════════════════════════════════════════

def parse_tslist(path):
	out = {}
	for line in open(path):
		p = line.split()
		if len(p) >= 3 and p[0] == 'TS':
			out[int(p[1])] = p[2]
	return out


def kinetics(level):
	'''Final populations from kinetics.csv and, if the tsdir has KMC/processinformation and a
	kmcE*.out file, the number of KMC events per TS. None if kinetics.csv is missing.'''
	kfile = os.path.join(level.finaldir, 'kinetics.csv')
	if not os.path.isfile(kfile):
		return None
	with open(kfile) as fh:
		rows = [r for r in csv.reader(fh) if r]
	hdr = [h.strip() for h in rows[0]]
	last = [x.strip() for x in rows[-1]]
	nmol = sum(int(x) for x in [y.strip() for y in rows[1]][1:])
	final = {h: int(v) for h, v in zip(hdr[1:], last[1:])}
	out = {'nmol': nmol, 'final': final, 't_end': float(last[0]), 'flux': None}
	if level.tsdir:
		pinfo = os.path.join(level.tsdir, 'KMC', 'processinformation')
		kmcout = sorted(glob.glob(os.path.join(level.tsdir, 'KMC', 'kmcE*.out')))
		if os.path.isfile(pinfo) and kmcout:
			procs = []
			for line in open(pinfo):
				p = line.split()
				if p and p[0] == 'Proc':
					procs.append((int(p[1]), int(p[3]), int(p[4]), int(p[5])))
			counts, sec = [], False
			for line in open(kmcout[0]):
				if 'counts per process' in line:
					sec = True
					continue
				if sec:
					p = line.split()
					if len(p) >= 2 and p[0].isdigit():
						counts.append(int(p[1]))
					elif counts:
						break
			flux = defaultdict(int)
			for (pn, ts, s1, s2), c in zip(procs, counts):
				flux[ts] += c
			out['flux'] = dict(flux)
	return out


def convergence(level):
	p = os.path.join(level.finaldir, 'convergence.txt')
	if not os.path.isfile(p):
		return None
	it = []
	for line in open(p):
		s = line.split()
		if len(s) == 3 and all(x.isdigit() for x in s):
			it.append(tuple(map(int, s)))
	return it


# ════════════════════════════════════════════════════════════════════════════
# Statistics
# ════════════════════════════════════════════════════════════════════════════

def stats(d):
	d = np.asarray(d, float)
	if not len(d):
		return dict(n=0, mae=np.nan, mse=np.nan, rmse=np.nan, mx=np.nan)
	return dict(n=len(d), mae=np.mean(np.abs(d)), mse=np.mean(d), rmse=np.sqrt(np.mean(d ** 2)),
				mx=d[np.argmax(np.abs(d))])



def kabsch(c1, c2):
	'''c2 rotated onto c1 (both already centred, same atom order).'''
	U, _, Vt = np.linalg.svd(c2.T @ c1)
	d = np.sign(np.linalg.det(U @ Vt))
	return c2 @ (U @ np.diag([1.0, 1.0, d]) @ Vt)


def imag_mode(modes_dir, t):
	'''(coordinates, displacement) in Angstrom of the imaginary mode of TS t, read from
	<modes_dir>/TSnnnn.molden (FINAL_*/normal_modes, as in RXVisualizer), or None.'''
	path = os.path.join(modes_dir, 'TS%04d.molden' % t)
	if not os.path.isfile(path):
		return None
	try:
		with warnings.catch_warnings():
			warnings.simplefilter('ignore')
			frq, coords, displ = arx.molden_vibration_parser(path)
	except Exception:
		return None
	if not frq or not displ:
		return None
	k = int(np.argmin(frq))
	if frq[k] >= 0:
		return None
	x = np.array([c[1:4] for c in coords], float)
	v = np.array(displ[k], float)
	if x.shape != v.shape:
		return None
	return x, v


def mode_in_frame(mode, xyz, ref=None):
	'''Displacement vectors of mode = (x, v) rotated into the frame of the coordinates xyz (same
	atoms, any orientation), scaled to a largest atomic displacement of 1, for the animation of the
	dashboard viewers. With ref (another displacement in the same frame) the sign is chosen to point
	the same way, so two levels vibrate in phase. None when x does not fit xyz (RMSD > 0.1 A).'''
	if mode is None:
		return None
	x, v = mode
	xyz = np.asarray(xyz, float)
	if xyz.shape != x.shape:
		return None
	a, b = x - x.mean(0), xyz - xyz.mean(0)
	U, _, Vt = np.linalg.svd(a.T @ b)
	d = np.sign(np.linalg.det(U @ Vt))
	R = U @ np.diag([1.0, 1.0, d]) @ Vt                      # a @ R ~ b
	if np.sqrt(((a @ R - b) ** 2).sum(1).mean()) > 0.1:
		return None
	w = v @ R
	n = np.linalg.norm(w, axis=1).max()
	if n <= 0:
		return None
	w = w / n
	if ref is not None and np.shape(ref) == w.shape and float((w * np.asarray(ref)).sum()) < 0:
		w = -w
	return np.round(w, 3).tolist()


def superimpose(m1, m2):
	'''Coordinates of m1 (centred) and m2 rotated onto m1 (Kabsch) when both have the same atom
	order; otherwise both only centred.'''
	c1 = np.asarray(m1['coords'], float)
	c2 = np.asarray(m2['coords'], float)
	c1 = c1 - c1.mean(0)
	c2 = c2 - c2.mean(0)
	if list(m1['symbols']) != list(m2['symbols']):
		return c1, c2
	return c1, kabsch(c1, c2)

def superimpose_fragments(ma, ca, mb, cb, max_maps=200):
	'''Products: each fragment of mb (its own bonds) is superimposed on the isomorphic fragment of
	ma, with the atoms mapped by graph isomorphism (the same atom index can sit in different
	fragments at the two levels, e.g. the free H of C3H2S + H). ca, cb: coordinates of ma and mb in
	the viewer frame. Fragments without a counterpart keep their place.'''
	cb = np.array(cb, float)
	ca = np.asarray(ca, float)
	used = set()
	comps_a = [sorted(c) for c in nx.connected_components(ma['_nx'])]
	for comp in sorted(nx.connected_components(mb['_nx']), key=len, reverse=True):
		ib = sorted(comp)
		gb = mb['_nx'].subgraph(ib)
		best = None
		for k, ia in enumerate(comps_a):
			if k in used or len(ia) != len(ib):
				continue
			gm = nx.algorithms.isomorphism.GraphMatcher(gb, ma['_nx'].subgraph(ia), node_match=_node_match)
			for n, mp in enumerate(gm.isomorphisms_iter()):
				if n >= max_maps:
					break
				A = ca[[mp[i] for i in ib]]
				B = cb[ib]
				fit = kabsch(A - A.mean(0), B - B.mean(0)) + A.mean(0)
				r = float(np.sqrt(((fit - A) ** 2).sum(1).mean()))
				if best is None or r < best[0]:
					best = (r, k, fit)
		if best is not None:
			used.add(best[1])
			cb[ib] = best[2]
	return cb


def fmt_stats(s):
	if not s['n']:
		return 'n=0'
	return ("n=%2d  MAE=%6.2f  MSE=%+6.2f  RMSE=%6.2f  max=%+7.2f"
			% (s['n'], s['mae'], s['mse'], s['rmse'], s['mx']))


# ════════════════════════════════════════════════════════════════════════════
# The whole comparison
# ════════════════════════════════════════════════════════════════════════════

# Display names of the match tiers (OMar's nomenclature): tier 1 = S-2, tier 2 = S-1
SIM_LABEL = {1: 'S-2', 2: 'S-1'}
QUANT_NAMES = {'de': 'E_TS', 'fwd': 'fwd barrier', 'rev': 'rev barrier', 'rxn': 'ΔE_rxn'}


class Comparison:
	'''Result of compare_levels(): levels, pairwise matches, clusters and the report.'''

	def __init__(self, levels, ref, rmsd_thr=RMSD_THR, frag_sep_thr=FRAG_SEP_THR,
				 species_names=None, refined=None, common=None, title=None):
		self.levels = {l.label: l for l in levels}
		self.order = [ref] + [l.label for l in levels if l.label != ref]
		self.ref = ref
		self.others = self.order[1:]
		self.rmsd_thr = rmsd_thr
		self.frag_sep_thr = frag_sep_thr
		self.names = {_norm_sig(k): v for k, v in (species_names or {}).items()}
		self.refined = refined      # (low_label, high_label) for section [0], or None
		self.common = common        # levels whose common S-2 set is analysed in [6], or None
		self.title = title or 'Comparison of reaction networks'
		self.report = []
		self.D = {lab: (l.data or load_level(l)) for lab, l in self.levels.items()}
		self._label_minima()
		self._match_all()
		self._cluster()

	# ── setup ───────────────────────────────────────────────────────────────
	def _label_minima(self):
		'''Common minimum names: the reference numbering when RMSD <= MIN_LABEL_THR, else the
		level's own number followed by its label in brackets, e.g. M10[UMA].'''
		R = self.D[self.ref]
		R['minlab'] = {i: str(i) for i in R['mins']}
		for l in self.others:
			best = {}
			for ia, (ib, r) in match_species(R, self.D[l], 'min').items():
				if r <= MIN_LABEL_THR and (ib not in best or r < best[ib][1]):
					best[ib] = (ia, r)
			self.D[l]['minlab'] = {i: (str(best[i][0]) if i in best else '%d[%s]' % (i, l))
								   for i in self.D[l]['mins']}

	def _match_all(self):
		self.level_pairs = [(self.ref, l) for l in self.others] + list(combinations(self.others, 2))
		self.PAIRS = {}
		for la, lb in self.level_pairs:
			self.PAIRS[(la, lb)] = match_levels(self.D[la], self.D[lb], self.rmsd_thr, self.frag_sep_thr)

	def _cluster(self):
		parent = {}

		def find(x):
			parent.setdefault(x, x)
			while parent[x] != x:
				parent[x] = parent[parent[x]]
				x = parent[x]
			return x

		for l in self.order:
			for t in self.D[l]['tss']:
				find((l, t))
		for (la, lb), (pairs, _, _) in self.PAIRS.items():
			for p in pairs:
				parent[find((la, p['a']))] = find((lb, p['b']))
		clusters = defaultdict(lambda: defaultdict(list))
		for l in self.order:
			for t in self.D[l]['tss']:
				clusters[find((l, t))][l].append(t)
		self._find = find
		self._clusters = clusters

		def cl_key(c):
			des = [self.D[l]['tss'][t]['de'] for l in self.order for t in c[l]]
			return (-sum(1 for l in self.order if c[l]), min(des))
		self.clusters = sorted(clusters.values(), key=cl_key)

	def cluster_of(self, label, ts):
		return self._clusters[self._find((label, ts))]

	def tier_of(self, la, ia, lb, ib):
		for key, flip in [((la, lb), False), ((lb, la), True)]:
			if key in self.PAIRS:
				for p in self.PAIRS[key][0]:
					if (p['a'], p['b']) == ((ib, ia) if flip else (ia, ib)):
						return p['tier']
		return None

	def tier1(self, label):
		'''S-2 pairs of the reference against one level.'''
		return [p for p in self.PAIRS[(self.ref, label)][0] if p['tier'] == 1]

	# ── labels ──────────────────────────────────────────────────────────────
	def species_name(self, m):
		g = _norm_sig(graph_sig(m))
		return self.names.get(g, g)

	def label_ts(self, l, tid):
		D = self.D[l]
		t = D['tss'][tid]
		ml = D.get('minlab', {})
		n = lambda i: 'M%s' % ml.get(i, i)
		if t['type'] == 'iso':
			return '%s<->%s' % (n(t['min_L']), n(t['min_R']))
		if t['type'] == 'diss':
			return '%s->%s' % (n(t['min_src']), canon_formula(t['formula']))
		return '%s<->%s' % (canon_formula(t['formula_L']), canon_formula(t['formula_R']))

	# ── report ──────────────────────────────────────────────────────────────
	def log(self, s=''):
		self.report.append(s)

	def build_report(self):
		self.report = []
		D, L, ALL, ref = self.D, self.others, self.order, self.ref
		log = self.log
		sep_txt = ('off' if self.frag_sep_thr is None else '%.2f Å' % self.frag_sep_thr)
		log('=' * 92)
		log('%s  %s  (ref. %s)' % (self.title, ' · '.join(L), ref))
		log('Matching: Stage 1 TS + path topology, Stage 2 path symmRMSD <= %s Å (S-2, else S-1); '
			'fragment-separation filter: %s' % (self.rmsd_thr, sep_txt))
		log('DE = Δ(E+ZPE) relative to the reference minimum of each level, kcal/mol')
		for l in ALL:
			lv = self.levels[l]
			log('  %-10s %s  [%s, ref. MIN%d]' % (l, lv.finaldir, D[l]['units'], D[l]['gmin']))
		log('=' * 92)
		if self.refined:
			self._section_refined()
		self._section_descriptors()
		self._section_species()
		self._section_matching()
		self._section_master()
		self._section_irc()
		self._section_energetics()
		self._section_freqs()
		self._section_kinetics()
		return self.report

	def _section_refined(self):
		'''[0] Low level -> its HL refinement, linked by the TS file name in TSlist_sorted.'''
		lo, hi = self.refined
		D, log = self.D, self.log
		Llo, Lhi = self.levels[lo], self.levels[hi]
		if not (Llo.tsdir and Lhi.tsdir):
			log('\n[0] %s → %s: the tsdir of one of the two levels is missing' % (lo, hi))
			return
		log('\n[0] %s → %s: NETWORK REFINEMENT (linked by the TSlist_sorted file name)' % (lo, hi))
		ll_f = {f: i for i, f in parse_tslist(os.path.join(Llo.tsdir, 'TSs', 'SORTED', 'TSlist_sorted')).items()}
		hl_f = {f: i for i, f in parse_tslist(os.path.join(Lhi.tsdir, 'TSs', 'SORTED', 'TSlist_sorted')).items()}
		self._refined_map = {il: hl_f[f] for f, il in ll_f.items() if f in hl_f}
		hts = os.path.join(Lhi.tsdir, 'TSs')
		scr = [l.split()[0] for l in open(os.path.join(hts, 'tslist_screened')) if l.strip().endswith('_out data')]
		disc = {scr[int(float(l.split()[0])) - 1]
				for l in list(open(os.path.join(hts, 'tslist_disconnected')))[1:] if l.strip()}
		rep = {scr[int(l.split()[0]) - 1] for l in open(os.path.join(hts, 'tslist_repeated')) if l.strip()}
		log("  %-7s%-16s%-26s%7s  →  %-7s%-26s%7s%7s%8s  path"
			% (lo + ' TS', 'file', 'reaction ' + lo, 'DE', hi + ' TS', 'reaction ' + hi, 'DE', 'ΔDE', 'RMSD_TS'))
		n_same = n_chg = 0
		ref_d = []
		for f, il in sorted(ll_f.items(), key=lambda x: x[1]):
			a = D[lo]['tss'].get(il)
			if a is None:
				continue
			s = "  %-7s%-16s%-26s%7.1f  →  " % (il, f.replace('.rxyz', ''), self.label_ts(lo, il), a['de'])
			ih = hl_f.get(f)
			if ih is None or ih not in D[hi]['tss']:
				key = f.split('_')[0] + '_out'
				why = ('disconnected (2+ frag.)' if key in disc else
					   'repeated' if key in rep else 'lost after screening (opt/IRC)')
				log(s + '—  [%s]' % why)
				continue
			b = D[hi]['tss'][ih]
			meth, _ = ts_topo(a, b)
			r = (symmrmsd(a, b) if meth in ('standard', 'bondlen') else
				 symmrmsd_fragmented(a, b) if meth == 'frag' else float('nan'))
			same = path_topo(a, b, D[lo], D[hi]) is not None
			n_same += same
			n_chg += not same
			ref_d.append(a['de'] - b['de'])
			log(s + "%-7s%-26s%7.1f%+7.1f%8.3f  %s" % (ih, self.label_ts(hi, ih), b['de'], a['de'] - b['de'], r,
													 'same' if same else 'CHANGES'))
		log('  Refined: %d/%d   same path: %d   path changes: %d   DE(%s)−DE(%s): %s'
			% (n_same + n_chg, len(D[lo]['tss']), n_same, n_chg, lo, hi, fmt_stats(stats(ref_d))))

	def _section_descriptors(self):
		D, ALL, log = self.D, self.order, self.log
		log('\n[1] GLOBAL NETWORK DESCRIPTORS')
		log('  %-26s' % '' + ''.join('%9s' % l for l in ALL))

		def row(name, fn):
			log('  %-26s' % name + ''.join('%9s' % fn(l) for l in ALL))

		row('TS in RXNet', lambda l: len(D[l]['tss']))
		for t in ('iso', 'diss', 'bipr'):
			row('  %s' % t, lambda l, t=t: sum(1 for x in D[l]['tss'].values() if x['type'] == t))
		row('  self-loop MINn<->MINn', lambda l: sum(1 for x in D[l]['tss'].values()
												  if x['type'] == 'iso' and x['min_L'] == x['min_R']))
		row('  PR<->PR same channel', lambda l: sum(1 for x in D[l]['tss'].values() if x['type'] == 'bipr'
												 and normalize_formula(x['formula_L']) == normalize_formula(x['formula_R'])))
		row('  CONN (RXNet.cg)', lambda l: sum(1 for x in D[l]['tss'].values() if x['conn'] == 'CONN'))
		row('  relevant (RXNet.rel)', lambda l: sum(1 for x in D[l]['tss'].values() if x['relevant']))
		row('  DE<150 (KMC window)', lambda l: sum(1 for x in D[l]['tss'].values() if x['de'] < 150))
		row('MIN', lambda l: len(D[l]['mins']))
		row('  conformer groups', lambda l: len(D[l]['conf']))
		row('PR (nodes)', lambda l: len(D[l]['prods']))
		row('  unique channels (formula)', lambda l: len({p['formula_set'] for p in D[l]['prods'].values()}))
		row('Barrierless (RXNet.barrless)', lambda l: len(D[l]['barrless']))
		row('|ν_imag| median (cm-1)', lambda l: '%.0f' % np.median([abs(x['imag']) for x in D[l]['tss'].values()]))
		row('|ν_imag| max (cm-1)', lambda l: '%.0f' % max(abs(x['imag']) for x in D[l]['tss'].values()))

		log('\n  Product channels found (lowest PR DE, kcal/mol):')
		chans = sorted({canon_formula(p['formula']) for l in ALL for p in D[l]['prods'].values()})
		log('  %-18s' % 'channel' + ''.join('%9s' % l for l in ALL))
		for ch in chans:
			vals = []
			for l in ALL:
				e = [p['de'] for p in D[l]['prods'].values() if canon_formula(p['formula']) == ch]
				vals.append('%9.1f' % min(e) if e else '%9s' % '—')
			log('  %-18s' % ch + ''.join(vals))

		conv = {l: convergence(self.levels[l]) for l in self.others}
		if any(conv.values()):
			log('\n  Exploration convergence (iter: TSs / ntrajs):')
			for l in self.others:
				if conv[l]:
					log('  %-5s ' % l + '  '.join('%d:%d/%d' % c for c in conv[l]))

	def _section_species(self):
		D, ALL, L, ref, log = self.D, self.order, self.others, self.ref, self.log
		log('\n[2] MINIMA (common labels = numbering of %s; [level] = only at that level)' % ref)
		mrows = defaultdict(dict)
		for l in ALL:
			for i_, m in D[l]['mins'].items():
				mrows[D[l]['minlab'][i_]][l] = m
		wm = max([6] + [len(k) + 3 for k in mrows])
		log('  %-*s%-34s' % (wm, 'MIN', 'species') + ''.join('%9s' % l for l in ALL))
		sp_dev = defaultdict(list)
		self.min_rows = []
		for k in sorted(mrows, key=lambda x: mrows[x][ref]['de'] if ref in mrows[x]
						else min(m['de'] for m in mrows[x].values())):
			any_m = next(iter(mrows[k].values()))
			s_ = '  %-*s%-34s' % (wm, 'M' + k, self.species_name(any_m))
			for l in ALL:
				m = mrows[k].get(l)
				s_ += '%9.2f' % m['de'] if m else '%9s' % '—'
				if m and l != ref and ref in mrows[k]:
					sp_dev[l].append(m['de'] - mrows[k][ref]['de'])
			log(s_)
			self.min_rows.append((k, self.species_name(any_m), {l: mrows[k][l]['de'] for l in mrows[k]}))
		log('  Deviation DE(level)−DE(%s) on common MIN:' % ref)
		for l in L:
			log('    %-5s %s' % (l, fmt_stats(stats(sp_dev[l]))))

		log('\n  PRODUCTS (origin: IRC = IRC end point [complex]; BL = barrierless min_diss)')
		log('  %-8s%-5s%-26s%8s%7s%10s  origin' % ('level', 'PR', 'species', 'DE', 'ZPE', 'd_frag(Å)'))
		for l in ALL:
			for i_, p_ in sorted(D[l]['prods'].items(), key=lambda x: x[1]['de']):
				org = 'BL' if 'min_diss' in p_['name'] else 'IRC'
				log('  %-8s%-5s%-26s%8.1f%7.2f%10.2f  %s (%s)'
					% (l, i_, self.species_name(p_), p_['de'], p_['zpe'], frag_sep(p_), org, p_['name']))

	def _section_matching(self):
		D, log = self.D, self.log
		log('\n[3] PAIRWISE REACTION MATCHING (TS + path)')
		for la, lb in self.level_pairs:
			pairs, unm, _ = self.PAIRS[(la, lb)]
			t1 = [p for p in pairs if p['tier'] == 1]
			t2 = [p for p in pairs if p['tier'] == 2]
			rs = defaultdict(int)
			for v in unm.values():
				rs[v] += 1
			bytype = defaultdict(int)
			for p in t1:
				bytype[D[la]['tss'][p['a']]['type']] += 1
			n_dem = sum(1 for p in pairs if p['demoted'])
			log("  %4s↔%-5s Stage1 (TS+path): %2d/%-2d  S-2: %2d (iso=%d, diss=%d, bipr=%d)  "
				"S-1: %2d  no match: %2d [%s]%s"
				% (la, lb, len(pairs), len(D[la]['tss']), len(t1), bytype['iso'], bytype['diss'], bytype['bipr'],
				   len(t2), len(unm), '  '.join('%s:%d' % kv for kv in sorted(rs.items())),
				   ('   (S-1 by fragment separation: %d)' % n_dem) if n_dem else ''))

	def _section_master(self):
		D, ALL, L, ref, log = self.D, self.order, self.others, self.ref, self.log
		log('\n[4] MASTER TABLE OF REACTIONS (S-2/S-1 clusters across the %d levels)' % len(ALL))
		log('  %3s %-34s' % ('#', 'reaction (label of %s or first level)' % ref) +
			''.join('%14s' % l for l in ALL) + '   match vs %s (%s)' % (ref, '/'.join(L)))
		self.master = []
		for k, c in enumerate(self.clusters, 1):
			ref_l = next(l for l in ALL if c[l])
			lbl = self.label_ts(ref_l, c[ref_l][0])
			cells = []
			for l in ALL:
				if c[l]:
					t = c[l][0]
					extra = '+%d' % (len(c[l]) - 1) if len(c[l]) > 1 else ''
					cells.append('TS%d%s:%.1f' % (t, extra, D[l]['tss'][t]['de']))
				else:
					cells.append('—')
			tiers = []
			for l in L:
				if c[ref] and c[l]:
					tr = self.tier_of(ref, c[ref][0], l, c[l][0])
					tiers.append(SIM_LABEL.get(tr, '?'))
				else:
					tiers.append('·')
			log('  %3d %-34s' % (k, lbl) + ''.join('%14s' % x for x in cells) + '   ' + '/'.join(tiers))
			self.master.append((k, lbl, c, tiers))
		log('  (cell = TSid:DE; "+n" = n more TSs of the same level in the cluster)')

		pres = defaultdict(int)
		for _, _, c, _ in self.master:
			pres[tuple(l for l in ALL if c[l])] += 1
		log('\n  Presence pattern of the reactions:')
		for k, v in sorted(pres.items(), key=lambda x: -x[1]):
			log('    %-20s %3d' % ('∩'.join(k), v))

	def _ends(self, l, t):
		x = self.D[l]['tss'][t]
		ml = self.D[l]['minlab']
		if x['type'] == 'iso':
			return tuple(sorted(['M%s' % ml[x['min_L']], 'M%s' % ml[x['min_R']]]))
		if x['type'] == 'diss':
			return ('M%s' % ml[x['min_src']], canon_formula(x['formula']))
		return tuple(sorted([canon_formula(x['formula_L']), canon_formula(x['formula_R'])]))

	def _section_irc(self):
		D, L, ref, log = self.D, self.others, self.ref, self.log
		log('\n[5] SAME TS (isomorphic graph + symmRMSD_TS<=%.1f) BUT DIFFERENT PATH  (IRC/MIN divergence)' % TS_ONLY_THR)
		for la, lb in self.level_pairs:
			pairs, unm, tso = self.PAIRS[(la, lb)]
			for ia, why in sorted(unm.items()):
				if ia in tso and tso[ia][1] <= TS_ONLY_THR:
					ib, r = tso[ia]
					log("  %sTS%-3s %-26s DE=%6.1f  ↔  %sTS%-3s %-26s DE=%6.1f  RMSD_TS=%.3f  [%s]"
						% (la, ia, self.label_ts(la, ia), D[la]['tss'][ia]['de'], lb, ib, self.label_ts(lb, ib),
						   D[lb]['tss'][ib]['de'], r, why))

		log('\n[5b] TS GEOMETRICALLY IDENTICAL TO %s (isomorphic graph, full RMSD_TS<=%.1f): SAME END POINTS?'
			% (ref, TS_ONLY_THR))
		self.irc_ok = {}
		for l in L:
			ok = bad = 0
			for ia, a in D[ref]['tss'].items():
				best = (None, np.inf)
				for ib, b in D[l]['tss'].items():
					if not graphs_isomorphic(a, b):
						continue
					r = symmrmsd(a, b)
					if r < best[1]:
						best = (ib, r)
				if best[0] is None or best[1] > TS_ONLY_THR:
					continue
				ib = best[0]
				same = self._ends(ref, ia) == self._ends(l, ib)
				ok += same
				bad += not same
				if not same:
					log("  %-5s TS%-3s %-24s ≡ %s TS%-3s %-24s RMSD_TS=%.3f  ΔDE_TS=%+.1f"
						% (l, ib, self.label_ts(l, ib), ref, ia, self.label_ts(ref, ia), best[1],
						   D[l]['tss'][ib]['de'] - a['de']))
			self.irc_ok[l] = (ok, bad)
			log('  %-5s TSs identical to %s: %2d   same end points: %2d   different end points: %2d'
				% (l, ref, ok + bad, ok, bad))

	def _section_energetics(self):
		D, L, ref, log = self.D, self.others, self.ref, self.log
		log('\n[6] ENERGETICS ON S-2 PAIRS vs %s  (Δ = level − %s, kcal/mol)' % (ref, ref))
		self.stats_rows = []
		for l in L:
			pairs = self.tier1(l)
			log('\n  %s  (S-2 = %d)' % (l, len(pairs)))
			for q in ('de', 'fwd', 'rev', 'rxn'):
				s = stats([D[l]['tss'][p['b']][q] - D[ref]['tss'][p['a']][q] for p in pairs])
				log('    %-13s %s' % (QUANT_NAMES[q], fmt_stats(s)))
				self.stats_rows.append((l, 'all', q, s))
			for t in ('iso', 'diss', 'bipr'):
				d = [D[l]['tss'][p['b']]['fwd'] - D[ref]['tss'][p['a']]['fwd'] for p in pairs
					 if D[ref]['tss'][p['a']]['type'] == t]
				if d:
					s = stats(d)
					log('    [%-4s] fwd barrier %s' % (t.upper(), fmt_stats(s)))
					self.stats_rows.append((l, t, 'fwd', s))

		if len(L) > 1:
			sets = {l: set(p['a'] for p in self.tier1(l)) for l in L}
			# reactions with a S-2 pair in every level of self.common (default: all the levels
			# with any S-2 pair, e.g. not PM7 in Si2OH6)
			with_t1 = [l for l in L if sets[l]]
			sub = [l for l in (self.common or with_t1) if l in L]
			common = set.intersection(*[sets[l] for l in sub]) if sub else set()
			line = '\n  %s S-2: %d' % ('∩'.join([ref] + sub), len(common))
			if set(with_t1) - set(sub):
				full = set.intersection(*[sets[l] for l in with_t1])
				line += '     %s S-2: %d' % ('∩'.join([ref] + with_t1), len(full))
			log(line)
			log('  On %s (n=%d), forward barrier:' % ('∩'.join([ref] + sub), len(common)))
			for l in sub + [x for x in L if x not in sub]:
				m = {p['a']: p['b'] for p in self.PAIRS[(ref, l)][0]}
				d = [D[l]['tss'][m[a]]['fwd'] - D[ref]['tss'][a]['fwd'] for a in common if a in m]
				log('    %-5s %s' % (l, fmt_stats(stats(d))))

		log('\n  Detail per reaction (%s-centred, every Stage 1 pair; * = S-1):' % ref)
		log('  %-6s%-26s%7s%8s%7s' % (ref + ' TS', 'reaction', 'DE', 'fwd', 'ν') +
			''.join('%7s%7s%7s%7s' % (l[:6], 'Δfwd', 'ν', 'RMSDc') for l in L))
		for ia in sorted(D[ref]['tss'], key=lambda x: D[ref]['tss'][x]['de']):
			a = D[ref]['tss'][ia]
			s = '  %-6s%-26s%7.1f%8.1f%7.0f' % (ia, self.label_ts(ref, ia), a['de'], a['fwd'], a['imag'])
			for l in L:
				p = next((p for p in self.PAIRS[(ref, l)][0] if p['a'] == ia), None)
				if p is None:
					s += '%7s%7s%7s%7s' % ('—', '', '', '')
					continue
				b = D[l]['tss'][p['b']]
				star = '*' if p['tier'] == 2 else ' '
				s += '%7s%+7.1f%7.0f%7.2f' % ('TS%d%s' % (p['b'], star), b['fwd'] - a['fwd'], b['imag'], p['rmax'])
			log(s)

	def _section_freqs(self):
		D, L, ref, ALL, log = self.D, self.others, self.ref, self.order, self.log
		log('\n[7] IMAGINARY FREQUENCIES')
		for l in L:
			pairs = self.tier1(l)
			if not pairs:
				log('  %-5s S-2: none' % l)
				continue
			ratio = [D[l]['tss'][p['b']]['imag'] / D[ref]['tss'][p['a']]['imag'] for p in pairs]
			dz = [D[l]['tss'][p['b']]['zpe'] - D[ref]['tss'][p['a']]['zpe'] for p in pairs]
			log('  %-5s S-2: ν_l/ν_ref median=%.2f  range=[%.2f,%.2f]   ΔZPE_TS MAE=%.2f kcal/mol'
				% (l, np.median(ratio), min(ratio), max(ratio), np.mean(np.abs(dz))))
		thr = 2.0 * max(abs(x['imag']) for x in D[ref]['tss'].values())
		log('  Flag |ν| > 2×max|ν_%s| (%.0f cm-1) on TSs without an S-2 counterpart in %s:' % (ref, thr, ref))
		self.nu_flags = {}
		for l in L:
			t1 = {p['b'] for p in self.tier1(l)}
			flag = [(t, x['imag']) for t, x in D[l]['tss'].items() if abs(x['imag']) > thr and t not in t1]
			self.nu_flags[l] = flag
			log('    %-5s ' % l + (', '.join('TS%d(%.0f)' % fv for fv in flag) or 'none'))
		log('  TSs without any counterpart (Stage 1) at ANY other level:')
		self.orphans = {}
		for l in ALL:
			orphan = [t for t in D[l]['tss'] if sum(1 for x in ALL if self.cluster_of(l, t)[x]) == 1]
			self.orphans[l] = orphan
			log('    %-5s ' % l + (', '.join('TS%d[%s,%.0f,ν=%.0f]' % (t, self.label_ts(l, t), D[l]['tss'][t]['de'],
																	D[l]['tss'][t]['imag']) for t in orphan) or 'none'))

	def _section_kinetics(self):
		D, ALL, ref, log = self.D, self.order, self.ref, self.log
		K = {l: kinetics(self.levels[l]) for l in ALL}
		self.K = K
		have = [l for l in ALL if K[l]]
		if not have:
			return
		log('\n[8] KMC KINETICS (AutoMeKin, kinetics.csv)')
		allch = sorted({canon_formula(h) for l in have for h in K[l]['final'] if not h.startswith('MIN')})
		self.channels = allch
		log('  %-18s' % 'channel' + ''.join('%9s' % l for l in have))
		for ch in allch:
			s = '  %-18s' % ch
			for l in have:
				v = sum(n for h, n in K[l]['final'].items() if not h.startswith('MIN') and canon_formula(h) == ch)
				s += '%8.1f%%' % (100 * v / K[l]['nmol'])
			log(s)
		log('  %-18s' % 'nmol' + ''.join('%9d' % K[l]['nmol'] for l in have))
		log('  %-18s' % 't_final (ps)' + ''.join('%9.3f' % K[l]['t_end'] for l in have))

		flux_levels = [l for l in have if K[l]['flux']]
		if not flux_levels:
			return
		log('\n  KMC flux per TS (events; counterpart in %s in brackets):' % ref)
		refined = getattr(self, '_refined_map', None) if self.refined else None
		for l in flux_levels:
			tot = sum(K[l]['flux'].values())
			items = sorted(K[l]['flux'].items(), key=lambda x: -x[1])
			m = {} if l == ref else {p['b']: (p['a'], p['tier']) for p in self.PAIRS[(ref, l)][0]}
			if refined is not None and self.refined == (l, ref):
				m = {il: (ih, 'f') for il, ih in refined.items()}
			log('   %s:' % l)
			for t, c in items:
				if t not in D[l]['tss']:
					continue
				hl = m.get(t)
				if l == ref:
					tag = ''
				elif hl:
					tag = '[%s TS%s%s%s]' % (ref, hl[0], '' if hl[1] in (1, 'f') else '*',
											 ' (filename)' if hl[1] == 'f' else '')
				else:
					tag = '[no %s]' % ref
				log('     TS%-4s%-26s DE=%6.1f  %6d (%5.1f%%) %s'
					% (t, self.label_ts(l, t), D[l]['tss'][t]['de'], c, 100 * c / tot, tag))

	# ── outputs ─────────────────────────────────────────────────────────────
	def write(self, outdir, figures=True):
		'''Write report.txt, matches.csv, pairs.csv, stats.csv, structures.json and (optionally)
		figures.'''
		os.makedirs(outdir, exist_ok=True)
		if not self.report:
			self.build_report()
		with open(os.path.join(outdir, 'report.txt'), 'w') as f:
			f.write('\n'.join(self.report) + '\n')
		self._write_csv(outdir)
		self.write_structures(os.path.join(outdir, 'structures.json'))
		if figures:
			self.plot(outdir)

	def write_structures(self, path):
		'''TS geometries of every S-2/S-1 pair against the reference, for the 3D viewer of the
		dashboard. The TS of the other level is superimposed on the reference TS (Kabsch, when both
		have the same atom order; otherwise both are only centred). Imaginary modes from
		FINAL_*/normal_modes go with them (mode_ref, mode; null when missing).'''
		D, ref = self.D, self.ref
		out = {'ref': ref, 'pairs': []}
		for l in self.others:
			for p in self.PAIRS[(ref, l)][0]:
				a, b = D[ref]['tss'][p['a']], D[l]['tss'][p['b']]
				ca, cb = superimpose(a, b)
				ma = mode_in_frame(imag_mode(self.modes_dir(ref), p['a']), ca)
				mb = mode_in_frame(imag_mode(self.modes_dir(l), p['b']), cb, ma)
				out['pairs'].append({
					'level': l, 'ts_ref': p['a'], 'ts': p['b'], 'match': SIM_LABEL[p['tier']],
					'type': a['type'], 'reaction': self.label_ts(ref, p['a']),
					'rmsd_ts': round(float(p['rmsd']['ts']), 4), 'rmsd_max': round(float(p['rmax']), 4),
					'de_ref': round(float(a['de']), 2), 'de': round(float(b['de']), 2),
					'nu_ref': round(float(a['imag'])), 'nu': round(float(b['imag'])),
					'symbols_ref': list(a['symbols']), 'xyz_ref': np.round(ca, 4).tolist(),
					'symbols': list(b['symbols']), 'xyz': np.round(cb, 4).tolist(),
					'mode_ref': ma, 'mode': mb,
					'ends': self._struct_ends(l, a, ca, p)})
		with open(path, 'w') as f:
			json.dump(out, f, separators=(',', ':'))

	def modes_dir(self, l):
		'''normal_modes folder of level l (FINAL_*/normal_modes).'''
		return os.path.join(self.levels[l].finaldir, 'normal_modes')

	def _struct_ends(self, l, ts_ref, c_ts_ref, p):
		'''End points (reactant side first) of a pair for the 3D viewer. The reference end is put in
		the frame of the reference TS and the end of the other level is superimposed on it.'''
		D, ref = self.D, self.ref
		out = []
		for k, (kind, i, j) in enumerate(p['path']):
			store = 'mins' if kind == 'min' else 'prods'
			ea, eb = D[ref][store][i], D[l][store][j]
			ca, cb = superimpose(ea, eb)
			if list(ea['symbols']) == list(ts_ref['symbols']):
				ca2 = kabsch(c_ts_ref, ca)
				if list(eb['symbols']) == list(ea['symbols']):
					cb = kabsch(ca2, cb)
				ca = ca2
			if kind == 'pr':
				cb = superimpose_fragments(ea, ca, eb, cb)

			def lab(lv, idx):
				if kind == 'min':
					return 'MIN%s' % D[lv].get('minlab', {}).get(idx, idx)
				return 'PR%d %s' % (idx, canon_formula(D[lv]['prods'][idx]['formula']))
			out.append({'side': 'left' if k == 0 else 'right', 'kind': kind,
						'id_ref': lab(ref, i), 'id': lab(l, j),
						'rmsd': round(float(p['rmsd']['ep%d' % k]), 4),
						'de_ref': round(float(ea['de']), 2), 'de': round(float(eb['de']), 2),
						'symbols_ref': list(ea['symbols']), 'xyz_ref': np.round(ca, 4).tolist(),
						'symbols': list(eb['symbols']), 'xyz': np.round(cb, 4).tolist()})
		return out

	def _write_csv(self, outdir):
		D, ALL, L, ref = self.D, self.order, self.others, self.ref
		with open(os.path.join(outdir, 'matches.csv'), 'w', newline='') as f:
			w = csv.writer(f)
			w.writerow(['cluster', 'reaction'] + ['%s_TS' % l for l in ALL] + ['%s_DE' % l for l in ALL] +
					   ['match_%s_vs_%s' % (l, ref) for l in L])
			for k, lbl, c, tiers in self.master:
				w.writerow([k, lbl] + [';'.join('TS%d' % t for t in c[l]) for l in ALL] +
						   ['%.2f' % D[l]['tss'][c[l][0]]['de'] if c[l] else '' for l in ALL] +
						   [t if t != '·' else '' for t in tiers])
		with open(os.path.join(outdir, 'pairs.csv'), 'w', newline='') as f:
			w = csv.writer(f)
			w.writerow(['level_a', 'level_b', 'TS_a', 'TS_b', 'type', 'match', 'method', 'rmsd_max', 'rmsd_ts',
						'DE_a', 'DE_b', 'fwd_a', 'fwd_b', 'rev_a', 'rev_b', 'rxn_a', 'rxn_b', 'nu_a', 'nu_b'])
			for (la, lb), (pairs, _, _) in self.PAIRS.items():
				for p in pairs:
					a, b = D[la]['tss'][p['a']], D[lb]['tss'][p['b']]
					w.writerow([la, lb, p['a'], p['b'], a['type'], SIM_LABEL[p['tier']], p['meth'], '%.4f' % p['rmax'],
								'%.4f' % p['rmsd']['ts']] +
							   ['%.2f' % v for q in ('de', 'fwd', 'rev', 'rxn') for v in (a[q], b[q])] +
							   ['%.0f' % a['imag'], '%.0f' % b['imag']])
		with open(os.path.join(outdir, 'stats.csv'), 'w', newline='') as f:
			w = csv.writer(f)
			w.writerow(['level', 'subset', 'quantity', 'n', 'MAE', 'MSE', 'RMSE', 'max'])
			for l, sub, q, s in self.stats_rows:
				w.writerow([l, sub, q, s['n']] + ['%.3f' % s[k] for k in ('mae', 'mse', 'rmse', 'mx')])

	def plot(self, outdir):
		'''Parity plots (barriers, reaction energies) and MAE bars for the S-2 pairs.'''
		import matplotlib
		matplotlib.use('Agg')
		import matplotlib.pyplot as plt
		D, L, ref = self.D, self.others, self.ref
		# AutoMeKin-X palette: reference in black, then blue / orange / green / purple
		cols = ['#1d4ed8', '#ea580c', '#16a34a', '#7c3aed', '#0891b2']
		mrk = ['s', '^', 'D', 'o', 'v']
		figdir = os.path.join(outdir, 'figs')
		os.makedirs(figdir, exist_ok=True)

		for q in ('fwd', 'rev', 'rxn'):
			f, ax = plt.subplots(figsize=(5.6, 5.4))
			lo, hi = np.inf, -np.inf
			for k, l in enumerate(L):
				pairs = self.tier1(l)
				x = [D[ref]['tss'][p['a']][q] for p in pairs]
				y = [D[l]['tss'][p['b']][q] for p in pairs]
				if not x:
					continue
				s = stats(np.array(y) - np.array(x))
				ax.scatter(x, y, s=42, marker=mrk[k % 5], color=cols[k % 5], edgecolor='white', lw=0.8,
						   label='%s  n=%d  MAE=%.2f' % (l, s['n'], s['mae']), zorder=3)
				lo, hi = min(lo, *x, *y), max(hi, *x, *y)
			if np.isfinite(lo):
				pad = 0.05 * (hi - lo) + 1
				ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color='#111827', lw=1, alpha=0.4, zorder=1)
				ax.set_xlim(lo - pad, hi + pad)
				ax.set_ylim(lo - pad, hi + pad)
			ax.set_xlabel('%s %s (kcal/mol)' % (QUANT_NAMES[q], ref))
			ax.set_ylabel('%s, other level (kcal/mol)' % QUANT_NAMES[q])
			ax.set_title('%s, S-2 pairs vs %s' % (QUANT_NAMES[q], ref))
			ax.grid(alpha=0.3)
			ax.legend(loc='upper left', fontsize=8)
			f.tight_layout()
			f.savefig(os.path.join(figdir, 'parity_%s.png' % q), dpi=200)
			plt.close(f)

		f, ax = plt.subplots(figsize=(6.6, 4))
		qs = ['de', 'fwd', 'rev', 'rxn']
		w = 0.8 / max(1, len(L))
		for k, l in enumerate(L):
			pairs = self.tier1(l)
			vals = [stats([D[l]['tss'][p['b']][q] - D[ref]['tss'][p['a']][q] for p in pairs])['mae'] for q in qs]
			xs = np.arange(len(qs)) + (k - (len(L) - 1) / 2) * w
			ax.bar(xs, vals, w * 0.92, color=cols[k % 5], label='%s (n=%d)' % (l, len(pairs)), zorder=3)
			for xx, v in zip(xs, vals):
				if np.isfinite(v):
					ax.text(xx, v, '%.2f' % v, ha='center', va='bottom', fontsize=7)
		ax.set_xticks(np.arange(len(qs)))
		ax.set_xticklabels([QUANT_NAMES[q] for q in qs])
		ax.set_ylabel('MAE vs %s (kcal/mol)' % ref)
		ax.set_yscale('log')
		ax.set_title('MAE vs %s (S-2 pairs)' % ref)
		ax.grid(alpha=0.3, axis='y')
		ax.legend(fontsize=8)
		f.tight_layout()
		f.savefig(os.path.join(figdir, 'bar_mae.png'), dpi=200)
		plt.close(f)


def annotate_graph(G, comp, label):
	'''Add the comparison to a network graph of one level (from RXReader.load_network on the same
	FINAL folder), for the Visualizer. TS edges and MIN nodes get
	- e_levels: dict level -> DE (kcal/mol, relative to the reference minimum of each level used in
	  the comparison, which may differ from the reference of G);
	- match_tier: tier against the reference level (1, 2) or None; for the reference level itself,
	  the best tier of its partners in the other levels;
	- only_in: True when no other level has that reaction/minimum.'''
	D = comp.D
	tier_vs_ref = {}
	if label != comp.ref:
		for p in comp.PAIRS[(comp.ref, label)][0]:
			tier_vs_ref[p['b']] = p['tier']
	else:
		for l in comp.others:
			for p in comp.PAIRS[(comp.ref, l)][0]:
				tier_vs_ref[p['a']] = min(p['tier'], tier_vs_ref.get(p['a'], 9))
	for u, v, ed in G.edges(data=True):
		name = str(ed.get('name', ''))
		if not name.startswith('TS') or name.startswith('TSb'):
			continue
		t = int(name[2:])
		if t not in D[label]['tss']:
			continue
		c = comp.cluster_of(label, t)
		ed['e_levels'] = {l: round(D[l]['tss'][c[l][0]]['de'], 2) for l in comp.order if c[l]}
		ed['match_tier'] = tier_vs_ref.get(t)
		ed['only_in'] = sum(1 for l in comp.order if c[l]) == 1
	bylab = defaultdict(dict)
	for l in comp.order:
		for i, lab in D[l]['minlab'].items():
			bylab[lab][l] = D[l]['mins'][i]['de']
	for n, nd in G.nodes(data=True):
		if not str(n).startswith('MIN'):
			continue
		i = int(str(n)[3:])
		if i not in D[label]['mins']:
			continue
		row = bylab[D[label]['minlab'][i]]
		nd['e_levels'] = {l: round(row[l], 2) for l in comp.order if l in row}
		nd['only_in'] = len(row) == 1
	return G


def compare_levels(levels, ref=None, **kwargs):
	'''Load every level and compare them. ref = label of the reference level (default: first).
	Keyword arguments go to Comparison (rmsd_thr, frag_sep_thr, species_names, refined, common,
	title).'''
	ref = ref or levels[0].label
	if ref not in [l.label for l in levels]:
		raise KeyError("Reference level %s is not among the levels" % ref)
	for l in levels:
		if l.data is None:
			load_level(l)
	comp = Comparison(levels, ref, **kwargs)
	comp.build_report()
	return comp
