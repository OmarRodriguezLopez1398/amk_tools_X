#!/usr/bin/env python3
'''Compare AutoMeKin reaction networks obtained at several levels of theory.

Example (formic acid, reference = PM7 TSs refined with DFT):
  amk_compare_levels.py \\
      -l PM7//DFT=pm7/FINAL_HL_FA  -l PM7=pm7/FINAL_LL_FA \\
      -l UMA=uma_fix/FINAL_LL_FA   -l MACE=mace_fix/FINAL_LL_FA \\
      --tsdir PM7//DFT=pm7/tsdirHL_FA --tsdir PM7=pm7/tsdirLL_FA \\
      --tsdir UMA=uma_fix/tsdirLL_FA --tsdir MACE=mace_fix/tsdirLL_FA \\
      --refined PM7=PM7//DFT -o compare_FA

Writes <outdir>/report.txt, matches.csv, pairs.csv, stats.csv and figs/.
'''
import argparse
import json
import os
import sys

import RXCompare as rxc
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
	ap.add_argument('-l', '--level', action='append', required=True, metavar='LABEL=FINALDIR',
					help='a level and its FINAL_LL_/FINAL_HL_ folder (repeat; the first one is the reference '
						 'unless --ref is given)')
	ap.add_argument('--ref', help='label of the reference level')
	ap.add_argument('--tsdir', action='append', metavar='LABEL=TSDIR',
					help='tsdir of a level: KMC flux per TS and, with --refined, section [0]')
	ap.add_argument('--units', action='append', metavar='LABEL=UNITS',
					help='energy units of a level, kcal/mol or hartree (default: from the folder name)')
	ap.add_argument('--ref-min', action='append', metavar='LABEL=MINn',
					help='reference minimum of a level (default: its global minimum)')
	ap.add_argument('--refined', metavar='LOW=HIGH',
					help='HIGH is the refinement of LOW (e.g. PM7=PM7//DFT): adds section [0], needs both tsdirs')
	ap.add_argument('--rmsd-thr', type=float, default=rxc.RMSD_THR, help='S-2 RMSD threshold (Å)')
	ap.add_argument('--frag-sep-thr', type=float, default=rxc.FRAG_SEP_THR,
					help='max change of inter-fragment distance for S-2 fragment-wise pairs (Å)')
	ap.add_argument('--no-frag-sep', action='store_true', help='switch off the fragment-separation filter')
	ap.add_argument('--common', help='comma-separated levels whose common S-2 reactions are analysed in [6] '
						 '(default: every level with S-2 pairs)')
	ap.add_argument('--names', help='JSON file mapping bond-graph signatures to species names')
	ap.add_argument('--title', default=None, help='title of the report')
	ap.add_argument('--no-figures', action='store_true')
	ap.add_argument('--no-html', action='store_true', help='do not write <outdir>/dashboard.html')
	ap.add_argument('-o', '--outdir', default='compare_levels')
	args = ap.parse_args(argv)

	finals = []
	for it in args.level:
		if '=' not in it:
			sys.exit("--level must look like LABEL=FINALDIR, got '%s'" % it)
		finals.append(it.split('=', 1))
	tsdirs, units, refs = _pairs(args.tsdir, '--tsdir'), _pairs(args.units, '--units'), _pairs(args.ref_min, '--ref-min')
	labels = [l for l, _ in finals]
	for d, what in [(tsdirs, '--tsdir'), (units, '--units'), (refs, '--ref-min')]:
		bad = set(d) - set(labels)
		if bad:
			sys.exit('%s names unknown level(s): %s' % (what, ', '.join(sorted(bad))))
	levels = [rxc.Level(l, f, tsdir=tsdirs.get(l), units=units.get(l), ref=refs.get(l)) for l, f in finals]

	refined = None
	if args.refined:
		refined = tuple(args.refined.split('=', 1))
		if len(refined) != 2 or set(refined) - set(labels):
			sys.exit('--refined must be LOW=HIGH with two known levels')
	names = json.load(open(args.names)) if args.names else None

	comp = rxc.compare_levels(levels, ref=args.ref, rmsd_thr=args.rmsd_thr,
							  frag_sep_thr=None if args.no_frag_sep else args.frag_sep_thr,
							  species_names=names, refined=refined, title=args.title,
							  common=args.common.split(',') if args.common else None)
	comp.write(args.outdir, figures=not args.no_figures)
	print('\n'.join(comp.report))
	if not args.no_html:
		rxd.write_dashboard(os.path.join(args.outdir, 'dashboard.html'), args.title or 'Multilevel screening',
							screening=args.outdir)
	print('\n[Saved] %s/report.txt, matches.csv, pairs.csv, stats.csv%s%s'
		  % (args.outdir, '' if args.no_figures else ', figs/', '' if args.no_html else ', dashboard.html'))


if __name__ == '__main__':
	main()
