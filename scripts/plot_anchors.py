import sys
from collections import defaultdict
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def histogram(pdf, counts, max_val, binsize, title):
	"""
	Plots a histogram given counts to existing pdf
	"""
	if not counts:
		# no distances (e.g. contig with a single anchor), nothing to plot
		return
	plt.figure()
	# only draw non-empty bins, so that large gaps do not create a huge number of bars
	bins = sorted(counts.keys())
	bin_edges = [idx * binsize for idx in bins]
	values = [counts[idx] for idx in bins]

	plt.bar(bin_edges, values, align='edge', width=binsize)
	plt.xlim(0, (max_val + 1) * binsize)
	plt.xlabel("Distance between adjacent anchors [bp]")
	plt.ylabel("Count")
	plt.xscale('symlog')
	plt.yscale('symlog')
	plt.title(title)
	plt.tight_layout()
	pdf.savefig()
	plt.close()         


def plot_anchor_distances(binsize, anchors_file, outfile_name):
	"""
	Plots a histogram of anchor distances over all reference contigs, as well
	as individual plots for each reference contig.
	"""

	histogram_all = defaultdict(lambda: 0)
	histogram_cur = defaultdict(lambda: 0)
	max_all = 0
	max_cur = 0
	prev_contig = ""
	prev_pos = None
	prev_sync = None
	is_start = True

	with PdfPages(outfile_name) as pdf:

		for line in open(anchors_file, 'r'):
			if line.startswith("syncmer_ID"):
				# header, skip
				continue
			if not line.strip():
				# skip empty lines
				continue
			fields = line.strip().split()
			if len(fields) < 3:
				sys.stderr.write("Error: input lines are too short.\n")
				sys.exit(1)
			contig = fields[1]
			if (contig != prev_contig):
				prev_pos = int(fields[2])
				prev_sync = fields[0]
				if is_start:
					prev_contig = contig
					is_start = False
					continue
				# plot histogram
				histogram(pdf, histogram_cur, max_cur, binsize, "contig " + prev_contig)
				histogram_cur = defaultdict(lambda: 0)
				prev_contig = contig
				max_cur = 0
			else:
				cur_pos = int(fields[2])
				assert prev_pos is not None
				distance = cur_pos - prev_pos
				if distance > 100000:
					print(contig, fields[0], prev_sync, cur_pos, prev_pos)
				bin_idx = distance // binsize
				histogram_cur[bin_idx] += 1
				histogram_all[bin_idx] += 1
				max_cur = max(max_cur, bin_idx)
				max_all = max(max_all, bin_idx)
				prev_pos = cur_pos
				prev_sync = fields[0]
			is_start = False

		# print histogram for last contig
		histogram(pdf, histogram_cur, max_cur, binsize, "contig " + prev_contig)
		# print histogram over all contigs
		histogram(pdf, histogram_all, max_all, binsize, "full genome")
		if not histogram_all:
			sys.stderr.write("Warning: no contig has more than one anchor, nothing to plot. No output file written.\n")


if __name__ == '__main__':
	if len(sys.argv) < 4:
		sys.stderr.write("Usage: python3 plot_anchors.py <binsize> <anchors.tsv> <outfile.pdf>\n")
		sys.exit(1)
	
	if not sys.argv[1].isdigit():
		sys.stderr.write("Error: argument provided for binsize is not a number.\n")
		sys.stderr.write("Usage: cat <anchors.tsv> | python3 plot_anchors.py <binsize> <anchors.tsv> <outfile.pdf>\n")
		sys.exit(1)
	
	binsize = int(sys.argv[1])
	if binsize <= 0:
		sys.stderr.write("Error: binsize must be larger than 0.\n")
		sys.exit(1)
	anchors_file = sys.argv[2]
	outfile_name = sys.argv[3]

	plot_anchor_distances(binsize, anchors_file, outfile_name)
	
