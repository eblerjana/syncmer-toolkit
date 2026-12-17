import math
import sys
from collections import defaultdict
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def log_bin_edges(max_distance, bins_per_decade):
	"""
	Bin edges equally spaced in log10, from 1 bp to just above max_distance
	"""
	n_bins = math.floor(math.log10(max_distance) * bins_per_decade) + 1
	return [10 ** (i / bins_per_decade) for i in range(n_bins + 1)]


def histogram(pdf, counts, bin_edges, title):
	"""
	Plots a histogram given counts (distance -> number of occurrences) to existing pdf
	"""
	if not counts:
		# no distances (e.g. contig with a single anchor), nothing to plot
		return
	plt.figure()
	plt.hist(list(counts.keys()), bins=bin_edges, weights=list(counts.values()))
	plt.xscale('log')
	plt.yscale('log')
	plt.xlim(bin_edges[0], bin_edges[-1])
	# start below 1, so that bins with a single count are visible
	plt.ylim(bottom=0.5)
	plt.xlabel("Distance between adjacent anchors [bp]")
	plt.ylabel("Count per log-spaced bin")
	plt.title(title)
	plt.tight_layout()
	pdf.savefig()
	plt.close()


def plot_anchor_distances(bins_per_decade, anchors_file, outfile_name):
	"""
	Plots a histogram of anchor distances over all reference contigs, as well
	as individual plots for each reference contig.
	"""

	histogram_all = defaultdict(int)
	# (contig, distance counts) in input order
	histograms = []
	nr_skipped = 0
	prev_contig = None
	prev_pos = None
	prev_sync = None

	with open(anchors_file, 'r') as infile:
		for line in infile:
			if line.startswith("#") or line.startswith("syncmer_ID"):
				# metadata lines and header, skip
				continue
			if not line.strip():
				# skip empty lines
				continue
			fields = line.strip().split()
			if len(fields) < 3:
				sys.stderr.write("Error: input lines are too short.\n")
				sys.exit(1)
			contig = fields[1]
			cur_pos = int(fields[2])
			if contig != prev_contig:
				histograms.append((contig, defaultdict(int)))
			else:
				distance = cur_pos - prev_pos
				if distance > 100000:
					print(contig, fields[0], prev_sync, cur_pos, prev_pos)
				if distance > 0:
					histograms[-1][1][distance] += 1
					histogram_all[distance] += 1
				else:
					# cannot be shown on a log axis
					nr_skipped += 1
			prev_contig = contig
			prev_pos = cur_pos
			prev_sync = fields[0]

	if nr_skipped > 0:
		sys.stderr.write("Warning: skipped " + str(nr_skipped) + " distances <= 0.\n")
	if not histogram_all:
		sys.stderr.write("Warning: no distances > 0 between adjacent anchors, nothing to plot. No output file written.\n")
		return

	# same bins for all plots, so that contigs can be compared
	bin_edges = log_bin_edges(max(histogram_all), bins_per_decade)
	with PdfPages(outfile_name) as pdf:
		for contig, counts in histograms:
			histogram(pdf, counts, bin_edges, "contig " + contig)
		histogram(pdf, histogram_all, bin_edges, "full genome")


if __name__ == '__main__':
	if len(sys.argv) < 4:
		sys.stderr.write("Usage: python3 plot_anchors.py <bins_per_decade> <anchors.tsv> <outfile.pdf>\n")
		sys.exit(1)
	
	if not sys.argv[1].isdigit():
		sys.stderr.write("Error: argument provided for bins_per_decade is not a number.\n")
		sys.stderr.write("Usage: python3 plot_anchors.py <bins_per_decade> <anchors.tsv> <outfile.pdf>\n")
		sys.exit(1)
	
	bins_per_decade = int(sys.argv[1])
	if bins_per_decade <= 0:
		sys.stderr.write("Error: bins_per_decade must be larger than 0.\n")
		sys.exit(1)
	anchors_file = sys.argv[2]
	outfile_name = sys.argv[3]

	plot_anchor_distances(bins_per_decade, anchors_file, outfile_name)
	
