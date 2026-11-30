#!/usr/bin/env python3
'''Join the results of the amk_tools_X tools into one interactive HTML dashboard (module RXDashboard).

Example (formic acid, PM7//DFT reference and UMA):
  amk_dashboard.py --screening res/1_screening --audit res/2_audit_UMA --submerged res/3_submerged \\
      --network "UMA: MLIP audit"=res/4_networks/network_UMA_audit.html \\
      -t "FA: UMA vs PM7//DFT" -o res/dashboard_FA.html

Every argument is optional; the page shows only the sections it is given. Network pages are
linked (relative to the dashboard), not embedded.
'''
import argparse
import os
import sys

import RXDashboard as rxd


def main(argv=None):
	ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	ap.add_argument('--screening', metavar='DIR', help='output folder of amk_compare_levels.py')
	ap.add_argument('--audit', action='append', metavar='DIR', help='output folder of amk_audit_mlip.py (repeat)')
	ap.add_argument('--submerged', metavar='DIR', help='output folder of amk_submerged.py')
	ap.add_argument('--network', action='append', metavar='NAME=FILE.html',
					help='RXVisualizer page to link (repeat)')
	ap.add_argument('-t', '--title', default="amk_tools_X results")
	ap.add_argument('--subtitle', default='')
	ap.add_argument('-o', '--output', default='dashboard.html')
	args = ap.parse_args(argv)

	out_dir = os.path.dirname(os.path.abspath(args.output))
	nets = []
	for it in args.network or []:
		name, path = it.split('=', 1) if '=' in it else (os.path.basename(it), it)
		if not os.path.isfile(path):
			print('[Warning] %s does not exist' % path, file=sys.stderr)
		nets.append((name, os.path.relpath(os.path.abspath(path), out_dir)))
	sc = rxd.load_screening(args.screening) if args.screening else None
	au = [rxd.load_audit(a) for a in args.audit or []]
	sb = rxd.load_submerged(args.submerged) if args.submerged else None
	for what, val in [('--screening', args.screening and sc), ('--submerged', args.submerged and sb)]:
		if val is None and getattr(args, what[2:]):
			print('[Warning] %s %s: no results' % (what, getattr(args, what[2:])), file=sys.stderr)
	rxd.write_dashboard(args.output, args.title, screening=sc, audits=au, submerged=sb, networks=nets,
						subtitle=args.subtitle)
	print('[Saved] %s' % args.output)


if __name__ == '__main__':
	main()
