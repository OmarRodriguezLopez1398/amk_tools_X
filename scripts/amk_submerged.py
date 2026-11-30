#!/usr/bin/env python3
'''Find submerged barriers (all TSs below the separated reactants) in AutoMeKin networks
(module RXSubmerged).

Example (formic acid, entrance channels HCO + OH and HOCO + H, three levels):
  amk_submerged.py -l PM7//DFT=pm7/FINAL_HL_FA -l UMA=uma_fix/FINAL_LL_FA -l MACE=mace_fix/FINAL_LL_FA \\
      --frag-energies UMA=frag_uma.json -e CHO+HO -e CHO2+H -o submerged_FA

Without -e every asymptote with two or more fragments is used as entrance channel.
Writes <outdir>/<label>/report.txt and channels.csv for every level and, with more than one
level, <outdir>/levels.txt (channels matched across levels).
'''
import argparse
import json
import os
import re
import sys

import RXCompare as rxc
import RXSubmerged as rxs
import RXDashboard as rxd


def _pairs(items, what):
	out = {}
	for it in items or []:
		if '=' not in it:
			sys.exit("%s must look like LABEL=VALUE, got '%s'" % (what, it))
		k, v = it.split('=', 1)
		out[k] = v
	return out


def main(argv=None):
	ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	ap.add_argument('-l', '--level', action='append', required=True, metavar='LABEL=FINALDIR')
	ap.add_argument('-e', '--entrance', action='append', metavar='FORMULA|PRn|NAME',
					help='entrance asymptote (repeat), e.g. CHO+HO, PR7 or a name from --names')
	ap.add_argument('--radicals', action='store_true',
					help='without -e, only entrances with at least one radical fragment')
	ap.add_argument('--frag-energies', action='append', metavar='LABEL=FILE.json',
					help='fragment energies of a level (products as sum of fragments)')
	ap.add_argument('--units', action='append', metavar='LABEL=UNITS')
	ap.add_argument('--ref-min', action='append', metavar='LABEL=MINn')
	ap.add_argument('--names', help='optional JSON file with your own species names, keyed by the automatic name '
					'(e.g. {"HOCHO": "HCOOH", "H2COO": "CH2OO (Criegee)"}) or by bond-graph signature; '
					'without it species get a condensed formula from their molecular graph')
	ap.add_argument('--window', type=float, default=rxs.WINDOW,
					help='also show channels with an effective barrier below this value (kcal/mol)')
	ap.add_argument('--show', choices=['open', 'submerged', 'low'], default='low')
	ap.add_argument('--no-html', action='store_true', help='do not write <outdir>/dashboard.html')
	ap.add_argument('-o', '--outdir', default='submerged')
	args = ap.parse_args(argv)

	finals = [it.split('=', 1) for it in args.level]
	if any(len(f) != 2 for f in finals):
		sys.exit('--level must look like LABEL=FINALDIR')
	units, refs, fes = _pairs(args.units, '--units'), _pairs(args.ref_min, '--ref-min'), _pairs(args.frag_energies, '--frag-energies')
	names = json.load(open(args.names)) if args.names else None
	results = []
	for lab, fin in finals:
		lev = rxc.Level(lab, fin, units=units.get(lab), ref=refs.get(lab))
		fe = rxs.load_frag_energies(fes[lab]) if lab in fes else None
		s = rxs.find_submerged(lev, args.entrance, frag_energies=fe, names=names, window=args.window,
							   radicals_only=args.radicals)
		sub = os.path.join(args.outdir, re.sub(r'[^A-Za-z0-9]+', '_', lab).strip('_'))
		print('\n'.join(s.write(sub, args.show)))
		results.append(s)
	if len(results) > 1:
		tab = rxs.compare_submerged(results, args.show)
		os.makedirs(args.outdir, exist_ok=True)
		with open(os.path.join(args.outdir, 'levels.txt'), 'w') as fh:
			fh.write('\n'.join(tab) + '\n')
		print('\n' + '\n'.join(tab))
	if not args.no_html:
		rxd.write_dashboard(os.path.join(args.outdir, 'dashboard.html'), 'Submerged barriers', submerged=args.outdir)
	print('\n[Saved] %s/%s' % (args.outdir, '' if args.no_html else ' (dashboard.html)'))


if __name__ == '__main__':
	main()
