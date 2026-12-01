'''Submerged barriers in AutoMeKin networks: reactions that start from separated fragments (an
"entrance channel", e.g. HCO + OH) and reach other species through transition states that all lie
below the energy of the separated reactants. At the low temperatures of the interstellar medium
only these channels (and barrierless ones) are open. Built on the minimax effective-barrier
search of channels.py (2-pyrrolidone analysis of the AutoMeKin-X LL paper).

Model of the network:
  - nodes: minima (MINn) and asymptotes. Product entries of prod.db with the same fragments (same
    bond graphs, e.g. PR3, PR7 and PR17 = HCO + OH) are merged into one asymptote. Its energy is
    the sum of the separated fragments when a --frag-energies file is given (recommended: the
    supermolecule energy of AutoMeKin, and the ZPE = 0 of barrierless products, can be off by
    more than 15 kcal/mol), otherwise the lowest prod.db energy (entries with ZPE > 0 first).
  - edges: every TS of RXNet (weight = its energy) and every barrierless channel of
    RXNet.barrless (weight = the energy of the asymptote: capture without a barrier).
For an entrance asymptote E0 the minimax search gives, for every other node, the path whose
highest point is lowest (the effective barrier). A channel is
  submerged   every TS along the best path is below E0 (effective barrier < 0)
  open        submerged and the end is below E0 (exothermic): possible at ~10 K
  low         effective barrier between 0 and the --window (default 5 kcal/mol)
Several levels can be analysed together: channels are matched by the bond-graph signature of the
species, so the table shows which level opens which channel.

Main entry points:
  find_submerged(level, entrances=None, ...)   one level, returns a Submerged
  compare_submerged([Submerged, ...])           table of channels across levels
'''
import csv
import heapq
import os
from collections import defaultdict

import RXCompare as rxc
from RXAudit import frag_key, load_frag_energies  # noqa: F401  (re-exported for scripts)

WINDOW = 5.0     # kcal/mol: "low" barriers shown together with the submerged ones


def species_key(m):
	'''Isomer-specific key (RXCompare.species_key): products are grouped into one asymptote only
	when their fragments are the same molecules, not merely the same bond types.'''
	return rxc.species_key(m)


class Submerged:
	'''Submerged channels of one level.'''

	def __init__(self, level, entrances=None, frag_energies=None, names=None, window=WINDOW,
				 radicals_only=False):
		self.level = level
		self.D = level.data or rxc.load_level(level)
		self.frag_energies = frag_energies
		self.raw_names = dict(names or {})        # keyed by the automatic name, e.g. {"HOCHO": "HCOOH"}
		self.names = {rxc._norm_sig(k): v for k, v in (names or {}).items() if '-' in k or '|' in k}
		self.window = window
		self._asymptotes()
		self._graph()
		self.entrances = self._pick_entrances(entrances, radicals_only)
		self.results = {e: self._search(e) for e in self.entrances}

	def name(self, key):
		'''--names entry if given, else the condensed formula from the molecular graph
		(RXCompare.species_name: HOCHO, HCO + OH, ...), so any system gets readable names.'''
		auto = self.autoname.get(key, key)
		return self.names.get(key.split(' #')[0]) or self.raw_names.get(auto) or auto

	# ── nodes ───────────────────────────────────────────────────────────────
	def _asymptotes(self):
		D = self.D
		fe, fref = self.frag_energies or ({}, None)
		ref = fref if fref is not None else D['ref_e']
		groups = defaultdict(list)
		for pid, p in D['prods'].items():
			groups[species_key(p)].append(pid)
		self.asym = {}
		self.pr2node = {}
		self.autoname = {species_key(m): rxc.species_name(m) for m in D['mins'].values()}
		for key, pids in groups.items():
			p0 = D['prods'][pids[0]]
			frags = rxc.split_mol(p0)
			fkeys = [frag_key(f) for f in frags]
			e_sum = sum(fe[k] for k in fkeys) - ref if fe and all(k in fe for k in fkeys) else None
			good = [i for i in pids if D['prods'][i]['zpe'] > 0] or pids
			e_db = min(D['prods'][i]['de'] for i in good)
			nrad = sum(1 for f in frags if sum(f['atomic_nums']) % 2)
			node = 'A:' + key
			self.autoname[key] = rxc.species_name(p0)
			self.asym[node] = {'key': key, 'prs': sorted(pids), 'e_db': e_db, 'e_frag': e_sum,
							   'e': e_sum if e_sum is not None else e_db, 'nfrag': len(frags),
							   'nrad': nrad, 'formula': rxc.canon_formula(p0['formula'])}
			for i in pids:
				self.pr2node[i] = node
		self.mins = {'MIN%d' % i: m for i, m in D['mins'].items()}

	def energy(self, node):
		return self.asym[node]['e'] if node in self.asym else self.mins[node]['de']

	def label(self, node):
		if node in self.asym:
			a = self.asym[node]
			return '%s [%s]' % (self.name(a['key']), ','.join('PR%d' % i for i in a['prs']))
		m = self.mins[node]
		return '%s (%s)' % (node, self.name(species_key(m)))

	# ── edges ───────────────────────────────────────────────────────────────
	def _graph(self):
		D = self.D
		self.adj = defaultdict(list)
		for t, ts in D['tss'].items():
			if ts['type'] == 'iso':
				a, b = 'MIN%d' % ts['min_L'], 'MIN%d' % ts['min_R']
			elif ts['type'] == 'diss':
				a, b = 'MIN%d' % ts['min_src'], self.pr2node[ts['pr_id']]
			else:
				a, b = self.pr2node[ts['pr_L']], self.pr2node[ts['pr_R']]
			if a == b:
				continue
			self.adj[a].append((b, ts['de'], 'TS%d' % t))
			self.adj[b].append((a, ts['de'], 'TS%d' % t))
		for t, bl in D['barrless'].items():
			if bl['type'] != 'diss' or bl['pr_id'] not in self.pr2node or bl['min_src'] not in D['mins']:
				continue
			a, b = 'MIN%d' % bl['min_src'], self.pr2node[bl['pr_id']]
			w = max(self.energy(a), self.energy(b))
			self.adj[a].append((b, w, 'BL%d' % abs(t)))
			self.adj[b].append((a, w, 'BL%d' % abs(t)))

	def _pick_entrances(self, entrances, radicals_only):
		if not entrances:
			out = [n for n, a in self.asym.items() if a['nfrag'] >= 2 and (not radicals_only or a['nrad'])]
			return sorted(out, key=self.energy)
		out = []
		for e in entrances:
			e = e.strip()
			if e.upper().startswith('PR') and e[2:].isdigit():
				n = self.pr2node.get(int(e[2:]))
				if n is None:
					raise KeyError('%s: %s is not in prod.db' % (self.level.label, e))
				out.append(n)
				continue
			want = rxc.normalize_formula(e)
			hits = [n for n, a in self.asym.items() if rxc.normalize_formula(a['formula']) == want]
			hits += [n for n, a in self.asym.items() if self.name(a['key']).replace(' ', '') == e.replace(' ', '')]
			if not hits:
				raise KeyError('%s: no asymptote with formula %s' % (self.level.label, e))
			out += [h for h in sorted(set(hits), key=self.energy) if h not in out]
		return out

	# ── minimax search ──────────────────────────────────────────────────────
	def _search(self, src):
		e0 = self.energy(src)
		NONE = -float('inf')          # no barrier yet (barrierless capture from the entrance)
		best = {src: (NONE, None, None)}
		pq = [(NONE, src)]
		while pq:
			h, u = heapq.heappop(pq)
			if h > best[u][0]:
				continue
			for v, w, edge in self.adj.get(u, []):
				if edge.startswith('BL') and src in (u, v):
					w = NONE
				nh = max(h, w)
				if v not in best or nh < best[v][0]:
					best[v] = (nh, u, edge)
					heapq.heappush(pq, (nh, v))
		out = []
		for node, (h, _, _) in best.items():
			if node == src:
				continue
			path = self._path(best, node)
			n_ts = sum(1 for _, e, _ in path if e.startswith('TS'))
			eff = None if h == NONE else h - e0
			end = self.energy(node) - e0
			if eff is None or eff < 0:
				cls = 'open' if end < 0 else 'submerged'
			elif eff <= self.window:
				cls = 'low'
			else:
				cls = 'barrier'
			out.append({'node': node, 'barrier': eff, 'dE': end, 'class': cls, 'path': path, 'n_ts': n_ts,
						'key': (self.asym[node]['key'] if node in self.asym else species_key(self.mins[node])),
						'kind': 'asym' if node in self.asym else 'min'})
		return sorted(out, key=lambda r: (r['barrier'] if r['barrier'] is not None else -1e9, r['dE']))

	@staticmethod
	def _path(best, dst):
		p = []
		while best[dst][1] is not None:
			_, u, e = best[dst]
			p.append((u, e, dst))
			dst = u
		return p[::-1]

	def _edge_e(self, e, a, b):
		if e.startswith('TS'):
			return self.D['tss'][int(e[2:])]['de']
		return max(self.energy(a), self.energy(b))

	def short(self, node):
		return self.name(node[2:]) if node.startswith('A:') else node

	def fmt_path(self, path, e0):
		s = [self.short(path[0][0])]
		for a, e, b in path:
			s.append('[%s %s] %s' % (e, 'no barrier' if e.startswith('BL') and a == path[0][0]
									 else '%+.1f' % (self._edge_e(e, a, b) - e0), self.short(b)))
		return ' -> '.join(s)

	# ── output ──────────────────────────────────────────────────────────────
	def report(self, show='low'):
		'''show: "open", "submerged" or "low" (default: all channels below the window).'''
		keep = {'open': {'open'}, 'submerged': {'open', 'submerged'},
				'low': {'open', 'submerged', 'low'}}[show]
		out = []
		log = out.append
		L, D = self.level.label, self.D
		log('=' * 100)
		log('Submerged barriers: %s  (%s)' % (L, self.level.finaldir))
		log('DE = Δ(E+ZPE) kcal/mol relative to MIN%d; effective barrier = highest TS of the best path '
			'minus the entrance asymptote' % D['gmin'])
		log('Asymptotes as %s' % ('sum of fragments (--frag-energies)' if self.frag_energies
								   else 'prod.db energy (no --frag-energies: may fail for barrierless products)'))
		log('=' * 100)
		log('\n[1] ASYMPTOTES (products grouped by fragments)')
		log('  %-34s %-18s %4s %4s %8s %8s  %s' % ('species', 'formula', 'frag', 'rad', 'prod.db', 'frag.sum', 'PRs'))
		for n in sorted(self.asym, key=self.energy):
			a = self.asym[n]
			log('  %-34s %-18s %4d %4d %8.1f %8s  %s' % (
				self.name(a['key'])[:34], a['formula'][:18], a['nfrag'], a['nrad'], a['e_db'],
				'%.1f' % a['e_frag'] if a['e_frag'] is not None else '-', ','.join('PR%d' % i for i in a['prs'])))
		log('\n[2] CHANNELS FROM EACH ENTRANCE ASYMPTOTE (open = submerged and exothermic, open at ~10 K)')
		for e in self.entrances:
			a = self.asym[e]
			rows = [r for r in self.results[e] if r['class'] in keep]
			log('\n  %s   E = %.1f   (%d radical%s)' % (self.label(e), a['e'], a['nrad'], '' if a['nrad'] == 1 else 's'))
			if not rows:
				log('    no submerged or low-barrier channels (< %.1f)' % self.window)
				continue
			for r in rows:
				log('    %-10s %-34s barrier %7s  ΔE %+7.1f  %d TS' % (
					r['class'], self.label(r['node'])[:34], _fb(r['barrier']), r['dE'], r['n_ts']))
				log('               %s' % self.fmt_path(r['path'], a['e']))
		log('\n[3] TSs BELOW THEIR OWN ASYMPTOTE (negative reverse barrier)')
		log('    Physically: a van der Waals or pre-reactive complex not collected as a MIN; with an MLIP')
		log('    it can also be a hallucination (product above its TS). Check.')
		n = 0
		for t, ts in sorted(D['tss'].items()):
			pids = [ts['pr_id']] if ts['type'] == 'diss' else [ts['pr_L'], ts['pr_R']] if ts['type'] == 'bipr' else []
			for node in sorted({self.pr2node[pid] for pid in pids}):
				if ts['de'] < self.energy(node):
					n += 1
					log('    TS%-4d %-28s DE %7.1f  <  %s %.1f' % (t, rxc.canon_formula(ts.get('formula', '')
																				 or ts.get('formula_L', '')), ts['de'],
														  self.name(self.asym[node]['key']), self.energy(node)))
		if not n:
			log('    none')
		return out

	def rows(self):
		for e in self.entrances:
			for r in self.results[e]:
				yield e, r

	def write(self, outdir, show='low'):
		os.makedirs(outdir, exist_ok=True)
		rep = self.report(show)
		with open(os.path.join(outdir, 'report.txt'), 'w') as fh:
			fh.write('\n'.join(rep) + '\n')
		with open(os.path.join(outdir, 'channels.csv'), 'w', newline='') as fh:
			w = csv.writer(fh)
			w.writerow(['entrance', 'E_entrance', 'target', 'kind', 'class', 'barrier', 'dE', 'n_ts', 'path',
						'entrance_key', 'target_key', 'target_name'])
			for e, r in self.rows():
				w.writerow([self.name(self.asym[e]['key']), '%.2f' % self.energy(e), self.label(r['node']),
							r['kind'], r['class'], '' if r['barrier'] is None else '%.2f' % r['barrier'], '%.2f' % r['dE'], r['n_ts'],
							self.fmt_path(r['path'], self.energy(e)), self.asym[e]['key'], r['key'], self.name(r['key'])])
		return rep


def _fb(b):
	return 'no TS' if b is None else '%+.1f' % b


def find_submerged(level, entrances=None, **kwargs):
	'''Submerged channels of one level (RXCompare.Level). entrances: list of formulas ("CHO+HO"),
	species names (from names) or PR labels; None = every asymptote with 2+ fragments. Keyword
	arguments go to Submerged (frag_energies, names, window, radicals_only).'''
	return Submerged(level, entrances, **kwargs)


def _bkey(r):
	return r['barrier'] if r['barrier'] is not None else -1e9


def compare_submerged(results, show='low'):
	'''Table of the channels across levels, matched by the bond-graph signature of the entrance and
	of the end species (the best channel for each signature in each level).'''
	labels = [s.level.label for s in results]
	table = defaultdict(dict)
	names = {}
	for s in results:
		for e, r in s.rows():
			k = (s.asym[e]['key'], r['key'])
			names[k] = (s.name(k[0]), s.name(k[1]))
			old = table[k].get(s.level.label)
			if old is None or _bkey(r) < _bkey(old):
				table[k][s.level.label] = r
	keep = {'open': {'open'}, 'submerged': {'open', 'submerged'}, 'low': {'open', 'submerged', 'low'}}[show]
	out = ['=' * 100, 'Submerged channels per level: effective barrier (kcal/mol) relative to the entrance asymptote;',
		   '"*" = open (submerged and exothermic), "-" = not connected at that level', '=' * 100]
	out.append('  %-26s %-30s ' % ('entrance', 'target') + ''.join('%12s' % l for l in labels))
	rows = [k for k, v in table.items() if any(r['class'] in keep for r in v.values())]
	for k in sorted(rows, key=lambda k: (names[k][0], min(_bkey(r) for r in table[k].values()))):
		cells = []
		for l in labels:
			r = table[k].get(l)
			cells.append('%12s' % ('-' if r is None else _fb(r['barrier']) + ('*' if r['class'] == 'open' else '')))
		out.append('  %-26s %-30s ' % (names[k][0][:26], names[k][1][:30]) + ''.join(cells))
	return out
