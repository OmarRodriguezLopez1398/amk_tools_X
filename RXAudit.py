'''Automatic detection of MLIP "hallucinations" in AutoMeKin networks, generalised from the
audit_network.py script and the DFT-validation protocol of the AutoMeKin-X LL paper
(FA, Si2OH6, 2-pyrrolidone).

A hallucination is a reaction that the MLIP finds but that does not exist at the reference level:
the TS collapses to another structure, its IRC connects other species, or the geometry or the
energy is physically impossible. The audit works in three layers:

  1. Structure and frequency checks on every MIN, TS and PR of the level (no reference needed):
     short    interatomic distance < SHORT_SCALE x (r_cov,i + r_cov,j)
     valence  atom with more neighbours than allowed (bond if d < AUDIT_SCALE x sum of radii);
              a TS may have one extra (forming/breaking) bond. Critical for H or two bonds too
              many; one extra bond on a heavy atom is only a warning (valence_high)
     dou      fragment with negative degree of unsaturation (H3, CH5, ...)
     zpe0     ZPE = 0 for a polyatomic MIN or TS
     energy   Delta(E+ZPE) below ENERGY_LOW kcal/mol from the reference minimum
     nu_abs   TS with |nu_1| > NU_ABS cm-1
     nu_rel   TS with |nu_1| > NU_REL_FACTOR x the largest |nu_1| of the comparison levels
     no_imag  TS without imaginary frequency;  2imag  second imaginary < -NU_2ND cm-1
     min_imag MIN with an imaginary frequency < -NU_MIN cm-1
     pr_above_ts  product (as a sum of fragments when --frag-energies is given) above its TS
  2. Chemistry the MLIP is likely not to describe (warnings): pairs of radicals or several radical
     fragments on a singlet surface (an MLIP without spin cannot tell a broken-symmetry state),
     bare heavy atoms (often triplet ground states), and concerted steps giving 3+ fragments.
  3. Uniqueness: the TS is matched (RXCompare Stage 1 + Stage 2) against the other levels given.
     The first --against level is the reference (typically PM7//DFT).

Each TS gets a verdict:
  confirmed    S-2 counterpart in the reference: already validated by DFT, never a hallucination
               (its flags are kept only as information)
  vdw          rearrangement of a bimolecular van der Waals complex, not a hallucination: PR <-> PR
               step with the same molecules on both sides AND in the TS, and the TS at most VDW_DE
               (5 kcal/mol) above the complex (only intermolecular energy is spent)
  conformer    conformer (TSinfo) of a confirmed TS with the same end points: another path through a
               conformer of a validated reaction, not a hallucination (a conformer with other end
               points keeps its score, -1)
  high/medium/low risk   every other TS, from a hallucination score with its reasons:
     in the TS itself (heavy)   critical flag +4, radical pair / bare atom / 3+ fragments in the TS
                                geometry +3, no or second imaginary +2, TS almost identical to one of
                                its minima (RMSD < 0.10 A) +3, very flat (|nu_1| < 100) +1,
                                one extra bond on a heavy atom +1; imaginary mode (normal_modes/
                                TSnnnn.molden) that leads to the end points -2, that does not +2
     in the end points (light)  critical flag +2, warning +0.5 (a radical-pair product is normal);
                                not scored for an end point that exists in the reference; one
                                extra bond on a heavy atom of an end point is never scored (it
                                is a stationary structure; real strained or ylidic minima have it)
     context                    S-2 counterpart in another level -2. Whether the TS or its end
                                points are missing from the reference is not scored (it says
                                nothing about the TS); the match column shows it.
     high >= 3, medium >= 1, low below (SCORE, RISK_HIGH, RISK_MEDIUM).
The DFT candidates (every TS that is not confirmed) are listed by score, then relevant network,
KMC flux and energy, and ORCA inputs can be written for them with the protocol of the paper (UKS
wB97M-V/def2-TZVPD, BrokenSym in mult = 1, OptTS + NumFreq and an IRC that reads the final
Hessian and orbitals).

Main entry points:
  audit_level(level, against=[...])   run the audit, returns an Audit
  Audit.write(outdir)                 report.txt, ts_audit.csv, flags.csv, dft_candidates.csv,
                                      structures.json
  Audit.write_dft_inputs(outdir)      ORCA inputs for the DFT candidates
  annotate_graph(G, audit)            verdicts and flags on a network graph, for the Visualizer
'''
import csv
import glob
import json
import os
import re
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

import RXCompare as rxc
import RXReader as arx

AUDIT_SCALE = 1.25     # bond for the valence check if d < AUDIT_SCALE * (r_cov,i + r_cov,j)
SHORT_SCALE = 0.70     # "too short" if d < SHORT_SCALE * (r_cov,i + r_cov,j)
ENERGY_LOW = -1000.0   # kcal/mol below the reference minimum
NU_ABS = 4000.0        # cm-1
NU_REL_FACTOR = 2.0    # |nu_1| > factor x largest |nu_1| of the comparison levels
NU_2ND = 100.0         # cm-1, second imaginary frequency of a TS
NU_MIN = 50.0          # cm-1, imaginary frequency of a minimum
PR_TS_MARGIN = 0.0     # kcal/mol, product above its TS by more than this
LOOSE_SEP = 2.0        # Angstrom, closest inter-fragment contact of a 'loose' TS

# Largest number of neighbours allowed (neutral, usual chemistry; hypervalent S/P/Si allowed)
MAX_VALENCE = {'H': 1, 'He': 0, 'Li': 1, 'Be': 2, 'B': 4, 'C': 4, 'N': 4, 'O': 2, 'F': 1, 'Ne': 0,
			   'Na': 1, 'Mg': 2, 'Al': 4, 'Si': 5, 'P': 5, 'S': 6, 'Cl': 1, 'Ar': 0,
			   'K': 1, 'Ca': 2, 'Ge': 4, 'As': 5, 'Se': 6, 'Br': 1, 'Kr': 0, 'I': 1}
# Standard valence for the degree of unsaturation 1 + sum n_i (v_i - 2) / 2
STD_VALENCE = {'H': 1, 'B': 3, 'C': 4, 'N': 3, 'O': 2, 'F': 1, 'Si': 4, 'P': 3, 'S': 2, 'Cl': 1,
			   'Ge': 4, 'As': 3, 'Se': 2, 'Br': 1, 'I': 1, 'Li': 1, 'Na': 1, 'K': 1}

CRITICAL = {'short', 'valence', 'dou', 'zpe0', 'energy', 'nu_abs', 'nu_rel', 'min_imag', 'pr_above_ts'}
WARNING = {'valence_high', 'radical_pair', 'bare_atom', 'multi_frag', 'no_imag', '2imag'}

ORCA_METHOD = 'UKS wB97M-V def2-TZVPD def2/J RIJCOSX DEFGRID3'

# Hallucination score of a TS that is not confirmed (no S-2 counterpart in the reference level).
# Evidence in the TS itself weighs most; flags of its end points weigh little (a radical-pair
# product is ordinary chemistry); the context says whether the reference explored that region.
SCORE = {
	'ts_critical': 4.0,     # each critical flag of the TS
	'ts_chem': 3.0,         # radical pair, bare atom or 3+ fragments in the TS geometry itself
	'ts_freq': 2.0,         # no imaginary frequency or a second one
	'ts_valence_high': 1.0,
	'near_end': 3.0,        # TS almost identical to one of its minima
	'flat': 1.0,            # |nu_1| < NU_FLAT
	'end_critical': 2.0,    # each critical flag of an end point
	'end_warning': 0.5,     # each warning of an end point
	'other_s2': -2.0,       # S-2 counterpart in another (non-reference) level
}
RISK_HIGH = 3.0          # score >= RISK_HIGH: high risk
RISK_MEDIUM = 1.0        # score >= RISK_MEDIUM: medium risk; below: low risk
NEAR_END = 0.10          # Angstrom, TS-MIN RMSD below which the TS is "the minimum"
NU_FLAT = 100.0          # cm-1
MODE_OK = 0.8           # imaginary mode leads to the end points if mode_check() >= this (FA: DFT-confirmed TSs 0.89-0.98)
MODE_BAD = 0.4          # ... and does not if mode_check() < this (random displacements: median 0.15-0.4)
VDW_DE = 5.0            # kcal/mol: max TS energy above the complex for a vdW rearrangement
END_IGNORED = {'valence_high'}   # end-point flags that are not evidence against the TS
BO_DECAY = 0.3          # Angstrom, decay of the bond-order-like function exp(-(d - r0) / BO_DECAY)
SCORE['mode_ok'] = -2.0
SCORE['mode_bad'] = 2.0
RISKS = ('high', 'medium', 'low')
VERDICTS = ('high', 'medium', 'low', 'vdw', 'conformer', 'confirmed')


# ════════════════════════════════════════════════════════════════════════════
# Charge and multiplicity
# ════════════════════════════════════════════════════════════════════════════

def read_charge_mult(finaldir):
	'''charge and mult from the AutoMeKin input (<mol>.dat next to the FINAL folder); (0, 1) if
	not found.'''
	parent = os.path.dirname(os.path.abspath(finaldir))
	mol = re.sub(r'^FINAL_(LL|HL)_', '', os.path.basename(os.path.normpath(finaldir)))
	cands = [os.path.join(parent, mol + '.dat')] + sorted(glob.glob(os.path.join(parent, '*.dat')))
	for path in cands:
		if not os.path.isfile(path):
			continue
		ch = mu = None
		for line in open(path, errors='ignore'):
			p = line.split()
			if len(p) >= 2 and p[0] == 'charge':
				ch = int(p[1])
			elif len(p) >= 2 and p[0] == 'mult':
				mu = int(p[1])
		if ch is not None or mu is not None:
			return (ch or 0), (mu or 1)
	return 0, 1


# ════════════════════════════════════════════════════════════════════════════
# Checks on one structure
# ════════════════════════════════════════════════════════════════════════════

def _dist(m):
	c = m['coords']
	return np.linalg.norm(c[:, None, :] - c[None, :, :], axis=2)


def _frag_electrons(f):
	return int(sum(f['atomic_nums']))


def dou(f):
	'''Degree of unsaturation of a fragment with standard valences (None if an element has none).'''
	tot = 1.0
	for s in f['symbols']:
		if s not in STD_VALENCE:
			return None
		tot += (STD_VALENCE[s] - 2) / 2.0
	return tot


def structure_flags(m, kind):
	'''Geometry flags of a molecule dictionary (from RXCompare.make_mol); kind = MIN, TS or PR.'''
	flags = []
	s = m['symbols']
	n = len(s)
	d = _dist(m)
	r = np.array([rxc.COV_RADII[x] for x in s])
	rsum = r[:, None] + r[None, :]
	short = [(i, j) for i, j in combinations(range(n), 2) if d[i, j] < SHORT_SCALE * rsum[i, j]]
	if short:
		i, j = min(short, key=lambda p: d[p] / rsum[p])
		flags.append(('short', '%s%d-%s%d %.2f A' % (s[i], i + 1, s[j], j + 1, d[i, j])))
	bonded = d < AUDIT_SCALE * rsum
	np.fill_diagonal(bonded, False)
	extra = 1 if kind == 'TS' else 0
	worst = None
	for i in range(n):
		mx = MAX_VALENCE.get(s[i])
		if mx is None:
			continue
		over = int(bonded[i].sum()) - (mx + extra)
		if over > 0:
			# one bond too many on a heavy atom happens in real strained or ylidic species (FA:
			# UMA MIN9-11, three-coordinate O, confirmed by DFT): warning; more, or on H: critical
			key = 'valence' if (over > 1 or s[i] == 'H') else 'valence_high'
			if worst is None or (key == 'valence' and worst[0] != 'valence'):
				worst = (key, '%s%d has %d neighbours' % (s[i], i + 1, int(bonded[i].sum())))
	if worst:
		flags.append(worst)
	for f in rxc.split_mol(m):
		du = dou(f)
		hydrogens_only = len(f['symbols']) > 2 and set(f['symbols']) == {'H'}
		if (du is not None and du < 0) or hydrogens_only:
			flags.append(('dou', 'fragment %s' % _formula(f['symbols'])))
	return flags


def _formula(syms):
	c = Counter(syms)
	order = (['C', 'H'] if 'C' in c else []) + sorted(e for e in c if e not in ('C', 'H') or 'C' not in c)
	return ''.join(e + (str(c[e]) if c[e] > 1 else '') for e in order)


def chemistry_flags(m, mult, kind='PR'):
	'''Warnings about chemistry an MLIP without spin is unlikely to describe. For a TS only when
	its fragments are already apart (closest contact >= LOOSE_SEP, e.g. roaming TSs): a tight TS
	is cut into fragments by the bonding cutoff without being a radical pair.'''
	flags = []
	frags = rxc.split_mol(m)
	if len(frags) < 2:
		return flags
	if kind == 'TS' and rxc.frag_sep(m) < LOOSE_SEP:
		return flags
	odd = [f for f in frags if _frag_electrons(f) % 2]
	if mult == 1 and len(odd) >= 2:
		flags.append(('radical_pair', '%d radical fragments on a singlet surface (%s)'
					  % (len(odd), ' + '.join(_formula(f['symbols']) for f in odd))))
	bare = [f['symbols'][0] for f in frags if len(f['symbols']) == 1 and f['symbols'][0] != 'H']
	if bare:
		flags.append(('bare_atom', 'bare atom(s) %s' % ', '.join(bare)))
	return flags


# ════════════════════════════════════════════════════════════════════════════
# Fragment energies (products as sum of fragments)
# ════════════════════════════════════════════════════════════════════════════

def frag_key(f):
	'''Key of a fragment in a --frag-energies file: normalised bond-graph signature
	(e.g. "HO-HO" for water) or the symbol of a bare atom.'''
	return rxc._norm_sig(rxc.graph_sig(f)) if len(f['symbols']) > 1 else f['symbols'][0]


def load_frag_energies(path):
	'''JSON file {fragment_key: {"E": ..., "ZPE": ...}} with absolute energies in kcal/mol, as
	written by the FA uma_fragments scripts. A key starting with "_" (e.g. "_FA") holds the
	reference minimum computed in the same way; otherwise the reference of the level is used.'''
	raw = json.load(open(path))
	ref = [v for k, v in raw.items() if k.startswith('_')]
	frags = {rxc._norm_sig(k) if '-' in k or '|' in k else k: v['E'] + v.get('ZPE', 0.0)
			 for k, v in raw.items() if not k.startswith('_')}
	return frags, (ref[0]['E'] + ref[0].get('ZPE', 0.0) if ref else None)


# ════════════════════════════════════════════════════════════════════════════
# The audit
# ════════════════════════════════════════════════════════════════════════════

class Audit:
	'''Result of audit_level().'''

	def __init__(self, level, against=(), charge=None, mult=None, frag_energies=None,
				 rmsd_thr=rxc.RMSD_THR, frag_sep_thr=rxc.FRAG_SEP_THR, nu_abs=NU_ABS,
				 nu_rel_factor=NU_REL_FACTOR, modes_dir=None):
		self.level = level
		self.modes_dir = modes_dir or os.path.join(level.finaldir, 'normal_modes')
		self.mode_info = {}
		self.against = list(against)
		self.D = level.data or rxc.load_level(level)
		for l in self.against:
			if l.data is None:
				rxc.load_level(l)
		ch, mu = read_charge_mult(level.finaldir)
		self.charge = ch if charge is None else charge
		self.mult = mu if mult is None else mult
		self.rmsd_thr, self.frag_sep_thr = rmsd_thr, frag_sep_thr
		self.nu_abs, self.nu_rel_factor = nu_abs, nu_rel_factor
		self.frag_energies = frag_energies
		self.kin = rxc.kinetics(level)
		self.flux = (self.kin or {}).get('flux') or {}
		self._pr_energies()
		self._flag_species()
		self._match()
		self._verdicts()

	# ── energies of the products ────────────────────────────────────────────
	def _pr_energies(self):
		'''pr_de: product energy used in the checks (sum of fragments when available).'''
		D = self.D
		self.missing_frags = set()
		for p in D['prods'].values():
			p['pr_frag_de'] = None
			p['pr_de'] = p['de']
		if not self.frag_energies:
			return
		fe, fref = self.frag_energies
		ref = fref if fref is not None else D['ref_e']
		for p in D['prods'].values():
			keys = [frag_key(f) for f in rxc.split_mol(p)]
			miss = [k for k in keys if k not in fe]
			if miss:
				self.missing_frags.update(miss)
				continue
			p['pr_frag_de'] = sum(fe[k] for k in keys) - ref
			p['pr_de'] = p['pr_frag_de']

	# ── layer 1 + 2 ─────────────────────────────────────────────────────────
	def _flag_species(self):
		D = self.D
		self.flags = {'MIN': defaultdict(list), 'TS': defaultdict(list), 'PR': defaultdict(list)}
		for i, m in D['mins'].items():
			F = self.flags['MIN'][i]
			F += structure_flags(m, 'MIN')
			if m['zpe'] == 0 and len(m['symbols']) > 1:
				F.append(('zpe0', 'ZPE = 0'))
			if m['de'] < ENERGY_LOW:
				F.append(('energy', 'DE = %.1f' % m['de']))
			if m['freqs'] and m['freqs'][0] < -NU_MIN:
				F.append(('min_imag', 'nu_1 = %.0f cm-1' % m['freqs'][0]))
		for i, p in D['prods'].items():
			F = self.flags['PR'][i]
			F += structure_flags(p, 'PR')
			F += chemistry_flags(p, self.mult)
			if p['de'] < ENERGY_LOW:
				F.append(('energy', 'DE = %.1f' % p['de']))
		ref_nu = [abs(t['imag']) for l in self.against for t in l.data['tss'].values() if t['imag'] < 0]
		self.nu_ref_max = max(ref_nu) if ref_nu else None
		for i, t in D['tss'].items():
			F = self.flags['TS'][i]
			F += structure_flags(t, 'TS')
			F += chemistry_flags(t, self.mult, 'TS')
			if t['zpe'] == 0 and len(t['symbols']) > 1:
				F.append(('zpe0', 'ZPE = 0'))
			if t['de'] < ENERGY_LOW:
				F.append(('energy', 'DE = %.1f' % t['de']))
			nu = t['imag']
			if nu >= 0:
				F.append(('no_imag', 'nu_1 = %.0f cm-1' % nu))
			elif abs(nu) > self.nu_abs:
				F.append(('nu_abs', '|nu_1| = %.0f > %.0f cm-1' % (abs(nu), self.nu_abs)))
			if nu < 0 and self.nu_ref_max and abs(nu) > self.nu_rel_factor * self.nu_ref_max:
				F.append(('nu_rel', '|nu_1| = %.0f > %.1f x %.0f cm-1'
						  % (abs(nu), self.nu_rel_factor, self.nu_ref_max)))
			if len(t['freqs']) > 1 and t['freqs'][1] < -NU_2ND:
				F.append(('2imag', 'nu_2 = %.0f cm-1' % t['freqs'][1]))
			for pid in self._ts_prods(t):
				p = D['prods'][pid]
				if len(rxc.split_mol(p)) >= 3 and t['type'] == 'diss':
					F.append(('multi_frag', 'one step to %d fragments (%s)'
							  % (len(rxc.split_mol(p)), rxc.canon_formula(p['formula']))))
				if p['pr_de'] > t['de'] + PR_TS_MARGIN:
					F.append(('pr_above_ts', 'PR%d at %.1f above the TS (%.1f)%s'
							  % (pid, p['pr_de'], t['de'],
								 ' [sum of fragments]' if p['pr_frag_de'] is not None else '')))

	@staticmethod
	def _ts_prods(t):
		if t['type'] == 'diss':
			return [t['pr_id']]
		if t['type'] == 'bipr':
			return [t['pr_L'], t['pr_R']]
		return []

	@staticmethod
	def ends(t):
		if t['type'] == 'iso':
			return [('MIN', t['min_L']), ('MIN', t['min_R'])]
		if t['type'] == 'diss':
			return [('MIN', t['min_src']), ('PR', t['pr_id'])]
		return [('PR', t['pr_L']), ('PR', t['pr_R'])]

	# ── layer 3 ─────────────────────────────────────────────────────────────
	def _match(self):
		'''partners[ts] = list of (level label, TS index, tier) of the other levels.'''
		self.partners = defaultdict(list)
		self.unmatched_reason = defaultdict(dict)
		for B in self.against:
			pairs, unmatched, _ = rxc.match_levels(self.D, B.data, self.rmsd_thr, self.frag_sep_thr)
			for p in pairs:
				self.partners[p['a']].append((B.label, p['b'], p['tier']))
			for t, why in unmatched.items():
				self.unmatched_reason[t][B.label] = why

	def _ends_in_ref(self):
		'''Which MIN and PR of the level also exist in the reference (first --against level):
		MIN by bond graph + symmRMSD <= MIN_LABEL_THR, PR by isomorphic fragments.'''
		self.in_ref = {'MIN': {}, 'PR': {}}
		if not self.against:
			return
		R = self.against[0].data
		for i, (j, r) in rxc.match_species(self.D, R, 'min').items():
			if r <= rxc.MIN_LABEL_THR:
				self.in_ref['MIN'][i] = j
		for i, (j, r) in rxc.match_species(self.D, R, 'pr').items():
			self.in_ref['PR'][i] = j

	def _near_end(self, ts):
		'''(MIN index, RMSD) of the end minimum closest to the TS (same atom order), or None.'''
		best = None
		for kind, i in self.ends(ts):
			if kind != 'MIN':
				continue
			m = self.D['mins'][i]
			if list(m['symbols']) != list(ts['symbols']):
				continue
			ca, cb = rxc.superimpose(ts, m)
			r = float(np.sqrt(((ca - cb) ** 2).sum(1).mean()))
			if best is None or r < best[1]:
				best = (i, r)
		return best

	def _imag_mode(self, t):
		'''(coordinates, displacement) of the imaginary mode of TS t from normal_modes/TSnnnn.molden
		(Angstrom), or None.'''
		return rxc.imag_mode(self.modes_dir, t)

	@staticmethod
	def _bo(syms, x):
		'''Bond-order-like matrix exp(-(d - r0) / BO_DECAY), r0 = sum of covalent radii, and distances.'''
		r = np.array([rxc.COV_RADII[s] for s in syms])
		d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
		np.fill_diagonal(d, 1.0)
		return np.exp(-(d - (r[:, None] + r[None, :])) / BO_DECAY), d

	@staticmethod
	def _mapped_edges(end, bt, syms):
		'''Bonds of an end point in the atom order of the TS. The geometry of an end point keeps
		the atom order of the run where it was first found, so equivalent atoms can be in another
		order than in the TS: the two H of FA, or whole groups (C3H3S UMA-S TS25: the C-H that
		carries the S in MIN16 is C2-H5 in the end point and C0-H6 in the TS). Same-element atoms
		are permuted to maximise the sum of the TS bond orders bt over the bonds of the end point,
		by local search with two moves: swap two atoms, and swap two heavy atoms and then re-place
		the hydrogens (a group swap, which a single swap cannot reach when each half lowers the
		score).'''
		edges = [tuple(e) for e in end['_nx'].edges()]
		n = len(syms)
		pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if syms[i] == syms[j]]
		hpairs = [(i, j) for i, j in pairs if syms[i] == 'H']
		heavy = [(i, j) for i, j in pairs if syms[i] != 'H']
		score = lambda p: sum(bt[p[i], p[j]] for i, j in edges)

		def descend(perm, cand):
			best, better = score(perm), True
			while better:
				better = False
				for i, j in cand:
					perm[i], perm[j] = perm[j], perm[i]
					sc = score(perm)
					if sc > best + 1e-9:
						best, better = sc, True
					else:
						perm[i], perm[j] = perm[j], perm[i]
			return best

		perm = list(range(n))
		best, better = descend(perm, pairs), True
		while better:
			better = False
			for i, j in heavy:
				trial = list(perm)
				trial[i], trial[j] = trial[j], trial[i]
				descend(trial, hpairs)
				sc = descend(trial, pairs)
				if sc > best + 1e-9:
					perm, best, better = trial, sc, True
		return {frozenset((perm[i], perm[j])) for i, j in edges}

	def mode_check(self, t):
		'''Does the imaginary mode of TS t form and break the bonds that differ between its end points?
		The bonds of the end points are first put in the atom order of the TS (_mapped_edges). Then
		dd = d(distance)/d(mode) for every pair that is bonded in the TS or in an end point; the
		result is |sum over the changing bonds of (+1 formed, -1 broken) x (-dd)| / sum over all
		those pairs of |dd|: 1 when the mode only stretches the bonds that are made and broken, in a
		consistent direction; near 0 when it mainly moves other bonds. Distances, not bond orders, so
		a late TS whose bond is already long still counts. None when it cannot be computed (no
		normal_modes, different atom order, or no bond changes, e.g. a rotamer).'''
		if t in self.mode_info:
			return self.mode_info[t]
		res = None
		ts = self.D['tss'][t]
		ends = self.ends(ts)
		mol = lambda kind, i: self.D['mins'][i] if kind == 'MIN' else self.D['prods'][i]
		mL, mR = mol(*ends[0]), mol(*ends[1])
		syms = list(ts['symbols'])
		m = self._imag_mode(t)
		if m is not None and list(mL['symbols']) == syms and list(mR['symbols']) == syms:
			x, v = m
			bt, d = self._bo(syms, x)
			rij = (x[:, None, :] - x[None, :, :])
			vij = (v[:, None, :] - v[None, :, :])
			dd = (rij * vij).sum(2) / d                      # change of the distances along the mode
			eL, eR = self._mapped_edges(mL, bt, syms), self._mapped_edges(mR, bt, syms)
			eT = set(map(frozenset, ts['_nx'].edges()))
			changed = [(tuple(p), +1 if p in eR else -1) for p in eL ^ eR]   # formed in R: +1, broken: -1
			tot = sum(abs(dd[tuple(p)]) for p in eL | eR | eT)
			if changed and tot > 0:
				res = float(abs(sum(-sg * dd[i, j] for (i, j), sg in changed)) / tot)
		self.mode_info[t] = res
		return res

	def _score(self, t, ts, own, endf, status, others_s2):
		'''Hallucination score and its reasons [(points, text)].'''
		W, why = SCORE, []
		okeys = {k for k, _ in own}
		for k, txt in own:
			if k in CRITICAL:
				why.append((W['ts_critical'], 'TS %s: %s' % (k, txt)))
			elif k in ('radical_pair', 'bare_atom', 'multi_frag'):
				why.append((W['ts_chem'], 'TS %s: %s' % (k, txt)))
			elif k in ('no_imag', '2imag'):
				why.append((W['ts_freq'], 'TS %s: %s' % (k, txt)))
			elif k == 'valence_high':
				why.append((W['ts_valence_high'], 'TS %s: %s' % (k, txt)))
		ne = self._near_end(ts)
		if ne and ne[1] < NEAR_END:
			why.append((W['near_end'], 'TS almost identical to MIN%d (RMSD %.3f A)' % ne))
		if ts['imag'] < 0 and abs(ts['imag']) < NU_FLAT:
			why.append((W['flat'], 'very flat TS (|nu_1| = %.0f cm-1)' % abs(ts['imag'])))
		mc = self.mode_check(t)
		if mc is not None and mc >= MODE_OK:
			why.append((W['mode_ok'], 'imaginary mode forms/breaks the bonds of the reaction (%.2f)' % mc))
		elif mc is not None and mc < MODE_BAD:
			why.append((W['mode_bad'], 'imaginary mode does not form/break the bonds of the reaction (%.2f)' % mc))
		for k, txt in endf:
			why.append((W['end_critical'] if k in CRITICAL else W['end_warning'], 'end %s' % txt))
		for l, i in others_s2:
			why.append((W['other_s2'], 'S-2 counterpart in %s (TS%d)' % (l, i)))
		return round(sum(p for p, _ in why), 2), why

	def _verdicts(self):
		'''confirmed = S-2 counterpart in the reference (first --against level, e.g. PM7//DFT):
		never a hallucination, its flags are only information. Every other TS gets a score and a
		risk: high (>= RISK_HIGH), medium (>= RISK_MEDIUM) or low.'''
		self._ends_in_ref()
		self.rows = []
		D = self.D
		ref = self.against[0].label if self.against else None
		for t, ts in sorted(D['tss'].items()):
			own = list(self.flags['TS'][t])
			endf = []
			for kind, i in dict.fromkeys(self.ends(ts)):  # an X<->X step has the same end twice
				if i in self.in_ref.get(kind, {}):           # confirmed by the reference: flags not scored
					continue
				endf += [(k, '%s%d: %s' % (kind, i, txt)) for k, txt in self.flags[kind][i]
						 if k not in END_IGNORED]
			keys = {k for k, _ in own} | {k for k, _ in endf}
			parts = self.partners.get(t, [])
			tiers = [tier for l, _, tier in parts if l == ref]
			others_s2 = [(l, i) for l, i, tier in parts if l != ref and tier == 1]
			if not self.against:
				status = 'n/a'
			elif 1 in tiers:
				status = 'S-2'
			elif tiers:
				status = 'S-1'
			else:
				status = 'orphan'
			vdw, not_vdw = self._vdw(t, ts)
			if status == 'S-2':
				score, why, verdict = 0.0, [], 'confirmed'
			elif vdw:
				score, why, verdict = 0.0, [(0.0, vdw)], 'vdw'
			else:
				score, why = self._score(t, ts, own, endf, status, others_s2)
				if not_vdw:
					why.append((0.0, not_vdw))
				if not why:
					why.append((0.0, 'no evidence against the TS (still to be validated: no S-2 counterpart)'))
				verdict = 'high' if score >= RISK_HIGH else 'medium' if score >= RISK_MEDIUM else 'low'
			self.rows.append({'ts': t, 'reaction': self.label_ts(t), 'de': ts['de'], 'nu1': ts['imag'],
							  'type': ts['type'], 'relevant': ts['relevant'], 'flux': self.flux.get(t, 0),
							  'flags': own, 'end_flags': endf, 'keys': keys, 'status': status,
							  'partners': parts, 'verdict': verdict, 'score': score,
							  'reasons': sorted(why, key=lambda x: -x[0]),
							  'why': self.unmatched_reason.get(t, {})})
		self.by_ts = {r['ts']: r for r in self.rows}
		self._conformers()

	def _vdw(self, t, ts):
		'''(text, None) when the TS only rearranges a bimolecular van der Waals complex; (None, why
		not) when both ends are the same complex but the TS is not; else (None, None). All of:
		(1) PR <-> PR step with the same fragments on both sides (e.g. CO + H2O <-> CO + H2O);
		(2) the TS keeps those molecules: its fragments (molecular graph) are the same;
		(3) the TS lies at most VDW_DE kcal/mol above the higher of the two complexes: moving the
		    molecules around each other only costs intermolecular (vdW, H-bond) energy, while
		    breaking or making a covalent bond costs tens of kcal/mol.
		Not a hallucination. A step that fails (2) or (3) is scored normally.'''
		if ts['type'] != 'bipr':
			return None, None
		L, R = self.D['prods'][ts['pr_L']], self.D['prods'][ts['pr_R']]
		fl, fr = rxc.split_mol(L), rxc.split_mol(R)
		if len(fl) < 2 or not rxc.frags_isomorphic(fl, fr):
			return None, None
		name = rxc.canon_formula(L['formula'])
		no = lambda why: (None, 'not a van der Waals complex although both ends are %s: %s' % (name, why))
		dE = float(ts['de']) - max(float(L['de']), float(R['de']))
		fail = []
		if not rxc.frags_isomorphic(rxc.split_mol(ts), fl):
			fail.append('the TS has other bonds (%s)' % rxc.graph_sig(ts))
		if dE > VDW_DE:
			fail.append('the TS is %.1f kcal/mol above the complex (vdW rearrangement <= %.0f)' % (dE, VDW_DE))
		if fail:
			return no('; '.join(fail))
		return ('rearrangement of the van der Waals complex %s (same molecules in both ends and in the TS; '
				'TS %.1f kcal/mol from the complex)' % (name, dE)), None

	def _reaction_key(self, t):
		'''End points of a TS as a set (MIN index, or product formula): conformer TSs of the same
		reaction have the same key.'''
		key = set()
		for kind, i in self.ends(self.D['tss'][t]):
			key.add(('MIN', i) if kind == 'MIN' else ('PR', rxc.canon_formula(self.D['prods'][i]['formula'])))
		return frozenset(key)

	def _conformers(self):
		'''A TS that AutoMeKin lists as a conformer (TSinfo) of a confirmed TS and that connects the
		same species is another path through a conformer of a validated reaction: verdict
		"conformer", not a hallucination and not a DFT candidate. A conformer of a confirmed TS with
		other end points keeps its score, with one point less.'''
		for grp in self.D.get('tsconf', []):
			conf = [t for t in grp if t in self.by_ts and self.by_ts[t]['verdict'] == 'confirmed']
			if not conf:
				continue
			for t in grp:
				r = self.by_ts.get(t)
				if r is None or r['verdict'] in ('confirmed', 'vdw'):
					continue
				same = [c for c in conf if self._reaction_key(c) == self._reaction_key(t)]
				if same:
					r['verdict'], r['score'], r['conformer_of'] = 'conformer', 0.0, same[0]
					r['reasons'] = [(0.0, 'conformer of TS%d (confirmed, %s) with the same end points'
									 % (same[0], ', '.join('%s TS%d' % (l, i) for l, i, tier in
														   self.by_ts[same[0]]['partners'] if tier == 1)))]
				else:
					r['reasons'] = sorted(r['reasons'] + [(-1.0, 'conformer of TS%d (confirmed) with other end points'
														   % conf[0])], key=lambda x: -x[0])
					r['score'] = round(r['score'] - 1.0, 2)
					r['verdict'] = ('high' if r['score'] >= RISK_HIGH else 'medium' if r['score'] >= RISK_MEDIUM
									else 'low')

	def label_ts(self, t):
		ts = self.D['tss'][t]
		if ts['type'] == 'iso':
			return 'MIN%d<->MIN%d' % (ts['min_L'], ts['min_R'])
		if ts['type'] == 'diss':
			return 'MIN%d->%s' % (ts['min_src'], rxc.canon_formula(ts['formula']))
		return '%s<->%s' % (rxc.canon_formula(ts['formula_L']), rxc.canon_formula(ts['formula_R']))

	def dft_candidates(self, min_risk='low'):
		'''TSs to validate with DFT (every TS that is not confirmed, down to min_risk), by
		hallucination score, then relevant network, KMC flux and energy.'''
		keep = set(RISKS[:RISKS.index(min_risk) + 1])
		rows = [r for r in self.rows if r['verdict'] in keep]
		return sorted(rows, key=lambda r: (-r['score'], not r['relevant'], -r['flux'], r['de']))

	# ── output ──────────────────────────────────────────────────────────────
	def report(self):
		L, D = self.level.label, self.D
		out = []
		log = out.append
		log('=' * 100)
		log('MLIP hallucination audit: %s  (%s)' % (L, self.level.finaldir))
		log('charge %d, multiplicity %d;  DE = Δ(E+ZPE) in kcal/mol relative to MIN%d'
			% (self.charge, self.mult, D['gmin']))
		if self.against:
			log('Compared with: ' + ', '.join('%s (%s)' % (l.label, l.finaldir) for l in self.against))
			log('Largest |ν1| of the comparison levels: %.0f cm-1 (flag > %.1f×)'
				% (self.nu_ref_max or 0, self.nu_rel_factor))
		if self.frag_energies:
			n = sum(1 for p in D['prods'].values() if p['pr_frag_de'] is not None)
			log('Products as sum of fragments: %d/%d%s' % (
				n, len(D['prods']), ('  (missing: %s)' % ', '.join(sorted(self.missing_frags)))
				if self.missing_frags else ''))
		else:
			log('Products with the prod.db energy (no --frag-energies)')
		log('=' * 100)
		log('MIN %d   TS %d   PR %d   RXNet.rel %d TS' % (len(D['mins']), len(D['tss']), len(D['prods']),
														 sum(1 for t in D['tss'].values() if t['relevant'])))

		log('\n[1] FLAGS PER SPECIES')
		for kind in ('MIN', 'TS', 'PR'):
			bykey = defaultdict(list)
			for i, fl in self.flags[kind].items():
				for k, _ in fl:
					bykey[k].append(i)
			if not bykey:
				log('  %-3s none' % kind)
				continue
			for k in sorted(bykey, key=lambda x: (x not in CRITICAL, x)):
				ids = sorted(set(bykey[k]))
				log('  %-3s %-13s %-8s %3d: %s%s' % (kind, k, 'critical' if k in CRITICAL else 'warning', len(ids),
												   ', '.join('%s%d' % (kind, i) for i in ids[:20]),
												   ' ...' if len(ids) > 20 else ''))

		ref = self.against[0].label if self.against else None
		log('\n[2] VERDICT PER TS')
		if ref:
			log('  confirmed = S-2 counterpart in %s (not a hallucination; flags only informative).' % ref)
			log('  conformer = conformer (TSinfo) of a confirmed TS with the same end points (not a hallucination).')
		log('  vdw = rearrangement of a bimolecular van der Waals complex: same molecules on both sides and in the TS,')
		log('        TS <= %.0f kcal/mol above the complex (not a hallucination).' % VDW_DE)
		nm = sum(1 for r in self.rows if self.mode_info.get(r['ts']) is not None)
		log('  Imaginary-mode check: %s' % ('%d TSs (%s)' % (nm, self.modes_dir) if os.path.isdir(self.modes_dir)
											 else 'off (no %s folder)' % self.modes_dir))
		log('  End points: flags not scored when the end point exists in %s; one extra bond on a heavy'
			% (self.against[0].label if self.against else 'the reference'))
		log('  atom of an end point (valence_high) is never scored (real in strained/ylidic minima).')
		log('  Other TSs: hallucination score = sum of the reasons; risk high >= %.0f, medium >= %.0f, low below.'
			% (RISK_HIGH, RISK_MEDIUM))
		cnt = Counter(r['verdict'] for r in self.rows)
		log('  ' + '   '.join('%s %d' % (v, cnt[v]) for v in VERDICTS if cnt[v]))
		log('  %-6s %-28s %7s %7s %4s %5s  %-7s %-10s %5s  %s' % ('TS', 'reaction', 'DE', 'ν1', 'rel', 'flux',
																  'match', 'verdict', 'score', 'reasons / counterpart'))
		order = {v: k for k, v in enumerate(VERDICTS)}
		for r in sorted(self.rows, key=lambda r: (order[r['verdict']], -r['score'], r['de'])):
			if r['verdict'] == 'confirmed':
				info = ', '.join('%s TS%d (%s)' % (l, i, rxc.SIM_LABEL[t]) for l, i, t in r['partners'])
				if r['keys']:
					info += '  [flags: %s]' % ', '.join(sorted(r['keys']))
			else:
				info = '; '.join(_reason(x) for x in r['reasons'])
			log('  %-6s %-28s %7.1f %7.0f %4s %5s  %-7s %-10s %5s  %s' % (
				'TS%d' % r['ts'], r['reaction'][:28], r['de'], r['nu1'], 'rel' if r['relevant'] else '',
				r['flux'] or '', r['status'], r['verdict'], '' if r['verdict'] in ('confirmed', 'conformer', 'vdw') else '%.1f' % r['score'],
				info))

		log('\n[3] CANDIDATES FOR DFT VALIDATION (by hallucination score, then relevant network, KMC flux, energy)')
		cands = self.dft_candidates()
		if not cands:
			log('  none')
		for k, r in enumerate(cands, 1):
			why = ', '.join('%s: %s' % kv for kv in sorted(r['why'].items()))
			log('  %2d. TS%-4d %-28s DE %6.1f  ν1 %6.0f  %-6s %5.1f  %s%s' % (
				k, r['ts'], r['reaction'][:28], r['de'], r['nu1'], r['verdict'], r['score'],
				'[rel] ' if r['relevant'] else '', ('no counterpart (%s)' % why) if why else ''))

		if self.kin:
			fin = self.kin['final']
			tot = sum(fin.values()) or 1
			bad_pr = defaultdict(set)
			for r in self.rows:
				if r['verdict'] == 'high':
					for pid in self._ts_prods(D['tss'][r['ts']]):
						bad_pr[rxc.canon_formula(D['prods'][pid]['formula'])].add(r['ts'])
			log('\n[4] KMC: final populations and channels that depend on high-risk TSs')
			for h, v in sorted(fin.items(), key=lambda kv: -kv[1]):
				if v:
					key = rxc.canon_formula(h) if '+' in h else h
					mark = ('  <- TS%s' % ', TS'.join(map(str, sorted(bad_pr[key])))) if key in bad_pr else ''
					log('  %-22s %6.1f%%%s' % (h, 100.0 * v / tot, mark))
		return out

	def write(self, outdir):
		os.makedirs(outdir, exist_ok=True)
		rep = self.report()
		with open(os.path.join(outdir, 'report.txt'), 'w') as fh:
			fh.write('\n'.join(rep) + '\n')
		with open(os.path.join(outdir, 'ts_audit.csv'), 'w', newline='') as fh:
			w = csv.writer(fh)
			w.writerow(['ts', 'reaction', 'type', 'de', 'nu1', 'relevant', 'kmc_flux', 'status', 'verdict',
						'score', 'reasons', 'flags', 'end_flags', 'partners'])
			for r in self.rows:
				w.writerow([r['ts'], r['reaction'], r['type'], '%.2f' % r['de'], '%.0f' % r['nu1'],
							int(r['relevant']), r['flux'], r['status'], r['verdict'],
							'' if r['verdict'] in ('confirmed', 'conformer', 'vdw') else '%.1f' % r['score'],
							'; '.join(_reason(x) for x in r['reasons']),
							'; '.join('%s: %s' % f for f in r['flags']),
							'; '.join('%s: %s' % f for f in r['end_flags']),
							'; '.join('%s TS%d %s' % (l, i, rxc.SIM_LABEL[t]) for l, i, t in r['partners'])])
		with open(os.path.join(outdir, 'flags.csv'), 'w', newline='') as fh:
			w = csv.writer(fh)
			w.writerow(['kind', 'id', 'flag', 'severity', 'detail'])
			for kind in ('MIN', 'TS', 'PR'):
				for i, fl in sorted(self.flags[kind].items()):
					for k, txt in fl:
						w.writerow([kind, i, k, 'critical' if k in CRITICAL else 'warning', txt])
		with open(os.path.join(outdir, 'dft_candidates.csv'), 'w', newline='') as fh:
			w = csv.writer(fh)
			w.writerow(['priority', 'ts', 'reaction', 'de', 'nu1', 'verdict', 'score', 'relevant', 'kmc_flux'])
			for k, r in enumerate(self.dft_candidates(), 1):
				w.writerow([k, r['ts'], r['reaction'], '%.2f' % r['de'], '%.0f' % r['nu1'], r['verdict'],
							'%.1f' % r['score'], int(r['relevant']), r['flux']])
		self.write_structures(os.path.join(outdir, 'structures.json'))
		return rep

	def write_structures(self, path):
		'''Geometries for the 3D viewer of the dashboard: every TS with its end points (oriented
		like the TS) and, when there is one, its counterpart in the reference superimposed.'''
		D = self.D
		ref = self.against[0] if self.against else None
		out = {'level': self.level.label, 'ref': ref.label if ref else None, 'ts': {}}
		r3 = lambda c: np.round(np.asarray(c, float), 4).tolist()
		for r in self.rows:
			t = D['tss'][r['ts']]
			ct = np.asarray(t['coords'], float)
			ct = ct - ct.mean(0)
			ends = []
			for k, (kind, i) in enumerate(self.ends(t)):
				m = D['mins'][i] if kind == 'MIN' else D['prods'][i]
				_, cm = rxc.superimpose(t, m)
				lab = 'MIN%d' % i if kind == 'MIN' else 'PR%d %s' % (i, rxc.canon_formula(m['formula']))
				ends.append({'side': 'left' if k == 0 else 'right', 'id': lab, 'de': round(float(m['de']), 2),
							 'symbols': list(m['symbols']), 'xyz': r3(cm)})
			mt = rxc.mode_in_frame(self._imag_mode(r['ts']), ct)
			e = {'symbols': list(t['symbols']), 'xyz': r3(ct), 'mode': mt, 'ends': ends}
			p = [(i, tier) for l, i, tier in r['partners'] if ref and l == ref.label]
			if p:
				i, tier = min(p, key=lambda x: x[1])
				tr = ref.data['tss'][i]
				_, cr = rxc.superimpose(t, tr)
				mr = rxc.mode_in_frame(rxc.imag_mode(os.path.join(ref.finaldir, 'normal_modes'), i), cr, mt)
				e['partner'] = {'level': ref.label, 'ts': i, 'match': rxc.SIM_LABEL[tier], 'de': round(float(tr['de']), 2),
								'nu1': round(float(tr['imag'])), 'symbols': list(tr['symbols']), 'xyz': r3(cr), 'mode': mr}
			elif r.get('conformer_of'):
				i = r['conformer_of']
				tr = D['tss'][i]
				_, cr = rxc.superimpose(t, tr)
				mr = rxc.mode_in_frame(self._imag_mode(i), cr, mt)
				e['partner'] = {'level': self.level.label, 'ts': i, 'match': 'conformer', 'de': round(float(tr['de']), 2),
								'nu1': round(float(tr['imag'])), 'symbols': list(tr['symbols']), 'xyz': r3(cr), 'mode': mr}
			out['ts'][str(r['ts'])] = e
		with open(path, 'w') as fh:
			json.dump(out, fh, separators=(',', ':'))

	def write_dft_inputs(self, outdir, nprocs=8, maxcore=4000, method=ORCA_METHOD, min_risk='low'):
		'''ORCA inputs for every DFT candidate: <outdir>/<label>_TS<n>/{ts_mlip.xyz, optts.inp,
		irc.inp} and a run_all.sh. Always UKS; BrokenSym 1,1 in mult = 1 (paper protocol).'''
		os.makedirs(outdir, exist_ok=True)
		tag = re.sub(r'[^A-Za-z0-9]+', '_', self.level.label).strip('_')
		bs = '%scf BrokenSym 1,1 end\n' if self.mult == 1 else ''
		dirs = []
		for r in self.dft_candidates(min_risk):
			t = self.D['tss'][r['ts']]
			d = os.path.join(outdir, '%s_TS%d' % (tag, r['ts']))
			os.makedirs(d, exist_ok=True)
			with open(os.path.join(d, 'ts_mlip.xyz'), 'w') as fh:
				fh.write('%d\n%s TS%d %s DE=%.2f nu1=%.0f risk=%s score=%.1f\n' % (
					len(t['symbols']), self.level.label, r['ts'], r['reaction'], r['de'], r['nu1'], r['verdict'], r['score']))
				for s, c in zip(t['symbols'], t['coords']):
					fh.write('%-2s %14.8f %14.8f %14.8f\n' % (s, c[0], c[1], c[2]))
			head = '%%pal nprocs %d end\n%%maxcore %d\n%s' % (nprocs, maxcore, bs)
			with open(os.path.join(d, 'optts.inp'), 'w') as fh:
				fh.write('! %s OptTS TightOpt TightSCF NumFreq\n%s' % (method, head))
				fh.write('%geom Calc_Hess true NumHess true Recalc_Hess 5 MaxIter 100 end\n')
				fh.write('* xyzfile %d %d ts_mlip.xyz\n' % (self.charge, self.mult))
			with open(os.path.join(d, 'irc.inp'), 'w') as fh:
				fh.write('! %s IRC TightSCF MORead\n%%moinp "optts.gbw"\n%s' % (method, head))
				fh.write('%irc MaxIter 100 InitHess read Hess_Filename "optts.hess" end\n')
				fh.write('* xyzfile %d %d optts.xyz\n' % (self.charge, self.mult))
			dirs.append(os.path.basename(d))
		with open(os.path.join(outdir, 'run_all.sh'), 'w') as fh:
			fh.write('#!/bin/bash\n# OptTS + IRC for the DFT candidates of %s (ORCA must be in PATH)\n'
					 'ORCA=${ORCA:-$(which orca)}\nfor d in %s; do\n  (cd $d && $ORCA optts.inp > optts.out '
					 '&& $ORCA irc.inp > irc.out)\ndone\n' % (self.level.label, ' '.join(dirs)))
		os.chmod(os.path.join(outdir, 'run_all.sh'), 0o755)
		return dirs


def _reason(x):
	'''"+3.0 text" for a reason of the score; only the text when it gives no points.'''
	return ('%+.1f %s' % x) if x[0] else x[1]


def audit_level(level, against=(), **kwargs):
	'''Audit one level (RXCompare.Level) against other levels (list of Level). Keyword arguments
	go to Audit (charge, mult, frag_energies=(dict, ref) from load_frag_energies, rmsd_thr,
	frag_sep_thr, nu_abs, nu_rel_factor).'''
	return Audit(level, against, **kwargs)


def annotate_graph(G, audit):
	'''Copy the audit onto a network graph of the same FINAL folder (RXReader.load_network):
	TS edges get audit_verdict, audit_status and audit_flags; MIN nodes get audit_flags.'''
	for u, v, ed in G.edges(data=True):
		name = str(ed.get('name', ''))
		if not name.startswith('TS') or name.startswith('TSb'):
			continue
		r = audit.by_ts.get(int(name[2:]))
		if r is None:
			continue
		ed['audit_verdict'] = r['verdict']
		ed['audit_score'] = '-' if r['verdict'] == 'confirmed' else '%.1f' % r['score']
		ed['audit_status'] = r['status']
		ed['audit_flags'] = ', '.join(sorted(r['keys'])) or '-'
	for n, nd in G.nodes(data=True):
		sn = str(n)
		kind = 'MIN' if sn.startswith('MIN') else 'PR' if sn.startswith('PR') else None
		if kind is None:
			continue
		try:
			i = int(sn[len(kind):])
		except ValueError:
			continue
		keys = {k for k, _ in audit.flags[kind].get(i, [])}
		nd['audit_flags'] = ', '.join(sorted(keys)) or '-'
		nd['audit_severity'] = 'critical' if keys & CRITICAL else 'warning' if keys else '-'
	return G
