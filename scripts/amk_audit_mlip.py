#!/usr/bin/env python3
'''Detect MLIP hallucinations in an AutoMeKin network (module RXAudit).

Example (formic acid: audit UMA against PM7//DFT and MACE):
  amk_audit_mlip.py UMA=uma_fix/FINAL_LL_FA --tsdir uma_fix/tsdirLL_FA \\
      -a PM7//DFT=pm7/FINAL_HL_FA -a MACE=mace_fix/FINAL_LL_FA \\
      --frag-energies frag_uma.json --dft-inputs -o audit_UMA

Writes <outdir>/report.txt, ts_audit.csv, flags.csv, dft_candidates.csv, structures.json and, with
--dft-inputs, <outdir>/dft/ (ORCA OptTS + IRC inputs for the candidates).
'''
import argparse
import os
import sys

import RXCompare as rxc
import RXAudit as rxa
import RXDashboard as rxd


def _level(it, what):
	if '=' not in it:
		sys.exit("%s must look like LABEL=FINALDIR, got '%s'" % (what, it))
	return it.split('=', 1)


def main(argv=None):
	ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	ap.add_argument('level', metavar='LABEL=FINALDIR', help='level to audit')
	ap.add_argument('-a', '--against', action='append', metavar='LABEL=FINALDIR',
					help='level to look for counterparts in (repeat); the first one is the reference '
						 '(e.g. PM7//DFT): an S-2 counterpart there confirms the TS')
	ap.add_argument('--tsdir', help='tsdir of the audited level (KMC flux per TS)')
	ap.add_argument('--units', action='append', metavar='LABEL=UNITS',
					help='energy units of a level, kcal/mol or hartree (default: from the folder name)')
	ap.add_argument('--ref-min', action='append', metavar='LABEL=MINn',
					help='reference minimum of a level (default: its global minimum)')
	ap.add_argument('--charge', type=int, help='charge (default: from <mol>.dat next to the FINAL folder)')
	ap.add_argument('--mult', type=int, help='multiplicity (default: from <mol>.dat, else 1)')
	ap.add_argument('--frag-energies', metavar='FILE.json',
					help='absolute E and ZPE (kcal/mol) of the separated fragments, keyed by bond-graph '
						 'signature; products are then taken as the sum of fragments')
	ap.add_argument('--normal-modes', metavar='DIR',
					help='folder with the TSnnnn.molden files of the audited level (default: FINALDIR/normal_modes); '
						 'used to check that the imaginary mode leads to the end points')
	ap.add_argument('--nu-abs', type=float, default=rxa.NU_ABS, help='|nu_1| flag (cm-1)')
	ap.add_argument('--nu-rel', type=float, default=rxa.NU_REL_FACTOR,
					help='flag |nu_1| above this factor x the largest |nu_1| of the --against levels')
	ap.add_argument('--rmsd-thr', type=float, default=rxc.RMSD_THR)
	ap.add_argument('--no-frag-sep', action='store_true', help='switch off the fragment-separation filter')
	ap.add_argument('--dft-inputs', action='store_true', help='write ORCA inputs for the DFT candidates')
	ap.add_argument('--dft-min-risk', choices=rxa.RISKS, default='low',
					help='write DFT inputs down to this hallucination risk (default: low = every TS that '
						 'is not confirmed by an S-2 counterpart in the reference)')
	ap.add_argument('--nprocs', type=int, default=8)
	ap.add_argument('--maxcore', type=int, default=4000)
	ap.add_argument('--no-html', action='store_true', help='do not write <outdir>/dashboard.html')
	ap.add_argument('-o', '--outdir', default='audit_mlip')
	args = ap.parse_args(argv)

	units = dict(_level(u, '--units') for u in args.units or [])
	refs = dict(_level(r, '--ref-min') for r in args.ref_min or [])
	lab, fin = _level(args.level, 'level')
	level = rxc.Level(lab, fin, tsdir=args.tsdir, units=units.get(lab), ref=refs.get(lab))
	against = []
	for it in args.against or []:
		l, f = _level(it, '--against')
		against.append(rxc.Level(l, f, units=units.get(l), ref=refs.get(l)))
	fe = rxa.load_frag_energies(args.frag_energies) if args.frag_energies else None

	au = rxa.audit_level(level, against, charge=args.charge, mult=args.mult, frag_energies=fe,
						 rmsd_thr=args.rmsd_thr, frag_sep_thr=None if args.no_frag_sep else rxc.FRAG_SEP_THR,
						 nu_abs=args.nu_abs, nu_rel_factor=args.nu_rel, modes_dir=args.normal_modes)
	rep = au.write(args.outdir)
	print('\n'.join(rep))
	if args.dft_inputs:
		dirs = au.write_dft_inputs(os.path.join(args.outdir, 'dft'), nprocs=args.nprocs, maxcore=args.maxcore,
								   min_risk=args.dft_min_risk)
		print('\n[DFT] %d inputs in %s/dft' % (len(dirs), args.outdir))
	if not args.no_html:
		rxd.write_dashboard(os.path.join(args.outdir, 'dashboard.html'), 'MLIP audit: %s' % lab, audits=[args.outdir])
	print('[Saved] %s/report.txt, ts_audit.csv, flags.csv, dft_candidates.csv%s'
		  % (args.outdir, '' if args.no_html else ', dashboard.html'))


if __name__ == '__main__':
	main()
