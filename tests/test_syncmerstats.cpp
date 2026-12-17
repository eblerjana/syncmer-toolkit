#include "doctest.h"
#include "syncmerstats.hpp"
#include <stdexcept>
#include "test_helpers.hpp"
#include <map>
#include <sstream>
#include <iostream>

using namespace std;

TEST_CASE("Test syncmerstats::count: counting.") {
	vector<int32_t> counts = {0,0,0};
	increase_syncmer_count(counts, 1);
	CHECK(counts[1] == 1);
	counts[0] = -1;
	increase_syncmer_count(counts, 0);
	CHECK(counts[0] == -1);
}

TEST_CASE("Test syncmerstats::visit: counting.") {
	vector<int32_t> counts = {0,2,3,6};
	unordered_set<long long int> seen;
	int32_t node = 2;
	visit(node, counts, seen);
	CHECK(counts[2] == 4);
	CHECK(seen.find(2) != seen.end());
}

TEST_CASE("Test syncmerstats::visit: mark syncmer as non-unique.") {
	vector<int32_t> counts(5,0);
	unordered_set<long long int> seen;
	int32_t first = 4;
	int32_t second = -4;
	visit(first, counts, seen);
	CHECK(counts[4] == 1);
	CHECK(seen.find(4) != seen.end());
	visit(second, counts, seen);
	CHECK(counts[4] == -1);
	CHECK(seen.find(-4) == seen.end());
}

TEST_CASE("Test syncmerstats::get_max: read sample file.") {
	string filename = string(TEST_DATA_DIR) + "small.1khash";
	CHECK(get_max(filename) == 11);
}

TEST_CASE("Test syncmerstats::get_max missing file.") {
	string non_existent = "non-existent.1khash";
	CHECK_THROWS_AS(get_max(non_existent), runtime_error);
}


static const string REPEATS_SYNCMERS =
	"syncmer_ID\ttotal_count\n"
	"1\t0\n" "2\t0\n" "3\t2\n" "4\t1\n" "5\t1\n" "6\t1\n"
	"7\t0\n" "9\t0\n" "10\t1\n" "11\t1\n";

// SPEC-GAP: the spec says to "fail with an error" but not how (return 1 vs. throw). All error cases
// below assume a return value of 1, like the other compute_* functions.
TEST_CASE("Test syncmerstats::compute_syncmer_anchors_from_paths") {
	string path = data_path("small.1path");
	string subset = data_path("small_subset.tsv");

	// easy example with two haplotypes
	string path_example1 = data_path("anchors1.1path");
	string subset_example1 = data_path("anchors1_subset.tsv");

	// multiple haplotypes
	string path_example2 = data_path("anchors2.1path");
	string subset_example2 = data_path("anchors2_subset.tsv");

	// reference path split to multiple contigs
	string path_example3 = data_path("anchors3.1path");
	string subset_example3 = data_path("anchors3_subset.tsv");

	// some haplotypes are reverse complemented
	string path_example4 = data_path("anchors4.1path");
	string subset_example4 = data_path("anchors4_subset.tsv");

	// some anchors are reversed
	string path_example5 = data_path("anchors5.1path");
	string subset_example5 = data_path("anchors5_subset.tsv");

	// haplotypes split in contigs, some with no candidates
	string path_example6 = data_path("anchors6.1path");
	string subset_example6 = data_path("anchors6_subset.tsv");

	// reference paths are not listed first in file, named paths
	string path_example7 = data_path("anchors7.1path");
	string subset_example7 = data_path("anchors7_subset.tsv");

	// no haplotypes, just reference path in graph
	string path_example8 = data_path("anchors8.1path");
	string subset_example8 = data_path("anchors8_subset.tsv");

	// H contains already removed candidates (order independence)
	string path_example9 = data_path("anchors9.1path");
	string subset_example9 = data_path("anchors9_subset.tsv");


	/* test if issues with missing input files are handled properly
	 */

	SUBCASE("non-existent reference sequence name") {
		// SPEC: anchors §Constraints/Must (unknown reference → error listing filenames); §T1
		string out = output_path("non-existent.tsv");
		string reference = "non-existant";
		REQUIRE(compute_syncmer_anchors_from_paths(path, subset, reference, out) == 1);
	}

	SUBCASE("output file cannot be created") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed.
		string out = output_path("non/existent/dir/output.tsv");
		string reference = "seq.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path, subset, reference, out) == 1);
	}

	SUBCASE("input path file cannot be opened") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed.
		string out = output_path("output.tsv");
		string non_existent_path = "non-existent.1path";
		string reference = "seq.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(non_existent_path, subset, reference, out) == 1);
	}

	SUBCASE("subset file cannot be opened") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed.
		string out = output_path("output.tsv");
		string reference = "seq.fa";
		string non_existent_subset = "non-existent-file.tsv";
		REQUIRE(compute_syncmer_anchors_from_paths(path, non_existent_subset, reference, out) == 1);	
	}

	/*
	 * test basic functionality of the anchors algorithm, with corner cases covered.
	 * */

	SUBCASE("test anchors example 1") {
		// SPEC: anchors §Anchor selection algorithm (prefix-max/suffix-min, conservative rule, not LIS); §Anchor definition
		string out = output_path("anchors1.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example1, subset_example1, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t123\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"7\t1\t62\n"
			"8\t1\t72\n"
			"12\t1\t112\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 2") {
		// SPEC: anchors §Anchor definition (candidate iff total_count == number of haplotypes); §Anchor selection algorithm
		string out = output_path("anchors2.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example2, subset_example2, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t123\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"2\t1\t12\n"
			"4\t1\t32\n"
			"5\t1\t42\n"
			"7\t1\t62\n"
			"12\t1\t112\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 3") {
		// SPEC: anchors §Contigs; §Out of Scope (non-reference contig spanning differently arranged reference contigs)
		string out = output_path("anchors3.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example3, subset_example3, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t43\n"
			"#reference_contig\t2\t33\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"6\t1\t22\n"
			"7\t1\t32\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 4") {
		// SPEC: anchors §Contigs (reverse-complemented contig not penalized); §Anchor definition (different orientation excluded)
		string out = output_path("anchors4.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example4, subset_example4, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t73\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"2\t1\t12\n"
			"5\t1\t42\n"
			"6\t1\t52\n"
			"7\t1\t62\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 5") {
		// SPEC: anchors §Output order and format (signed reference ID); §Anchor selection algorithm (orientation, tie → forward); §Contigs (reference contig split across contigs)
		string out = output_path("anchors5.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example5, subset_example5, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t83\n"
			"#reference_contig\t2\t33\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"-2\t1\t12\n"
			"4\t1\t32\n"
			"7\t1\t62\n"
			"8\t1\t72\n"
			"9\t2\t2\n"
			"10\t2\t12\n"
			"11\t2\t22\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 6") {
		// SPEC: anchors §Contigs (arbitrary contig order, contigs without candidates); §Output order and format
		string out = output_path("anchors6.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example6, subset_example6, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t33\n"
			"#reference_contig\t2\t33\n"
			"#reference_contig\t3\t23\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"2\t1\t12\n"
			"3\t1\t22\n"
			"4\t2\t2\n"
			"5\t2\t12\n"
			"6\t2\t22\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 7") {
		// SPEC: anchors §Output order and format (storage order, I-line name / sequence-number fallback); §Haplotypes and the reference haplotype
		string out = output_path("anchors7.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example7, subset_example7, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\tchrB\t28\n"
			"#reference_contig\t1\t42\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\tchrB\t0\n"
			"2\tchrB\t5\n"
			"3\tchrB\t17\n"
			"4\t1\t3\n"
			"5\t1\t10\n"
			"6\t1\t24\n"
			"7\t1\t31\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("test anchors example 8") {
		// SPEC: anchors §Haplotypes and the reference haplotype (number of haplotypes = number of source references); §Anchor definition
		string out = output_path("anchors8.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example8, subset_example8, reference, out) == 0);
		string expected_output = 
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t53\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"3\t1\t22\n"
			"4\t1\t42\n";
		REQUIRE(read_file(out) == expected_output);
	}

	// output without any anchors for small.1path with seq.fa as reference
	const string no_anchors =
		"#syncmer_length\t9\n"
		"#reference_contig\t1\t17\n"
		"#reference_contig\t2\t13\n"
		"syncmer_ID\treference_contig\treference_position\n";

	// writes a subset TSV into the test output directory and returns its path
	auto write_subset = [](const string& name, const string& content) {
		string tsv = output_path(name);
		ofstream(tsv) << content;
		return tsv;
	};

	SUBCASE("other source file as reference: same anchor set") {
		// SPEC: anchors §T4 (each source file as reference: same anchor set)
		string out = output_path("anchors1_hap.tsv");
		string reference = "hap.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example1, subset_example1, reference, out) == 0);
		string expected_output =
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t123\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"7\t1\t62\n"
			"8\t1\t72\n"
			"12\t1\t112\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("reversed haplotype as reference: orientation reported relative to it") {
		// SPEC: anchors §T4; §Output order and format (signed ID relative to the chosen reference)
		string out = output_path("anchors4_hap1.tsv");
		string reference = "hap1.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example4, subset_example4, reference, out) == 0);
		string expected_output =
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t73\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"-7\t1\t2\n"
			"-6\t1\t12\n"
			"-5\t1\t22\n"
			"-2\t1\t52\n"
			"-1\t1\t62\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("tie treated as forward relative to the chosen reference") {
		// SPEC: anchors §Anchor selection algorithm (tie → forward)
		// with hap1.fa as reference, hap2's contig -5 -6 7 8 is a 2:2 tie, treated as forward:
		// 7 and 8 differ in orientation, 5 and 6 are out of order -> 5-8 removed; 3 differs in orientation
		string out = output_path("anchors5_hap1.tsv");
		string reference = "hap1.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example5, subset_example5, reference, out) == 0);
		string expected_output =
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t83\n"
			"#reference_contig\t2\t33\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"-4\t1\t42\n"
			"2\t1\t62\n"
			"-1\t1\t72\n"
			"9\t2\t2\n"
			"10\t2\t12\n"
			"11\t2\t22\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("no candidates: no anchor lines") {
		// SPEC: anchors §T4; §Output order and format (metadata lines also written without anchors)
		string out = output_path("anchors_no_candidates.tsv");
		string reference = "seq.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path, subset, reference, out) == 0);
		REQUIRE(read_file(out) == no_anchors);
	}

	SUBCASE("non-candidate ID not in the graph is ignored") {
		// SPEC: anchors §Constraints/Must (non-candidate ID ignored, no bounds check)
		string out = output_path("anchors_invalid_subset.tsv");
		string reference = "seq.fa";
		string invalid_subset = data_path("small_subset_invalid.tsv");
		REQUIRE(compute_syncmer_anchors_from_paths(path, invalid_subset, reference, out) == 0);
		REQUIRE(read_file(out) == no_anchors);
	}

	SUBCASE("empty subset file: no anchor lines") {
		// SPEC: anchors §T4; §Output order and format (metadata lines also written without anchors)
		string out = output_path("anchors_empty_subset.tsv");
		string reference = "seq.fa";
		string empty_subset = data_path("small_subset_empty.tsv");
		REQUIRE(compute_syncmer_anchors_from_paths(path, empty_subset, reference, out) == 0);
		REQUIRE(read_file(out) == no_anchors);
	}

	SUBCASE("path file without h line") {
		// SPEC: anchors §Output order and format (no h line → syncmer length unknown → error)
		string no_h = data_path("anchors_no_h_line.1path");
		string out = output_path("anchors_no_h_line_out.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(no_h, subset_example1, reference, out) == 1);
	}

	SUBCASE("candidate in the graph but not on the reference") {
		// SPEC: anchors §Constraints/Must (candidate not found on / more than once on the reference → error)
		// syncmer 7 only occurs in seq2.fa, but is listed as present in both source files
		string tsv = write_subset("anchors_candidate_not_on_ref.tsv", "syncmer_ID\ttotal_count\n7\t2\n");
		string out = output_path("anchors_candidate_not_on_ref_out.tsv");
		string reference = "seq.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path, tsv, reference, out) == 1);
	}

	SUBCASE("candidate not in the graph") {
		// SPEC: anchors §Constraints/Must (candidate not found on / more than once on the reference → error)
		string tsv = write_subset("anchors_candidate_not_in_graph.tsv", read_file(subset_example1) + "99\t2\n");
		string out = output_path("anchors_candidate_not_in_graph_out.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example1, tsv, reference, out) == 1);
	}

	SUBCASE("candidate occurring twice on the reference") {
		// SPEC: anchors §Constraints/Must (candidate not found on / more than once on the reference → error)
		// syncmer 2 occurs twice on the only (reference) path of anchors8
		string tsv = write_subset("anchors_candidate_twice.tsv", "syncmer_ID\ttotal_count\n1\t1\n2\t1\n");
		string out = output_path("anchors_candidate_twice_out.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example8, tsv, reference, out) == 1);
	}

	SUBCASE("malformed subset file") {
		// SPEC: anchors §T1 (error on malformed lines)
		string out = output_path("anchors_malformed_out.tsv");
		string reference = "ref.fa";
		SUBCASE("non-numeric count") {
			string tsv = write_subset("anchors_malformed_count.tsv", "syncmer_ID\ttotal_count\n1\t2\n3\tabc\n");
			REQUIRE(compute_syncmer_anchors_from_paths(path_example1, tsv, reference, out) == 1);
		}
		SUBCASE("missing count column") {
			string tsv = write_subset("anchors_malformed_column.tsv", "syncmer_ID\ttotal_count\n1\t2\n3\n");
			REQUIRE(compute_syncmer_anchors_from_paths(path_example1, tsv, reference, out) == 1);
		}
		SUBCASE("non-numeric ID") {
			string tsv = write_subset("anchors_malformed_id.tsv", "syncmer_ID\ttotal_count\n1\t2\nx\t2\n");
			REQUIRE(compute_syncmer_anchors_from_paths(path_example1, tsv, reference, out) == 1);
		}
	}

	SUBCASE("test anchors example 9: H contains candidates removed by an earlier path") {
		// SPEC: anchors §Anchor selection algorithm (H always contains all candidates; order independence)
		// hapA removes 2 (orientation); hapB has H = [0,2,1,3], so 3 and 2 are removed there.
		// If 2 were dropped from H after hapA, hapB would give [0,2,3] and keep 3.
		string out = output_path("anchors9.tsv");
		string reference = "ref.fa";
		REQUIRE(compute_syncmer_anchors_from_paths(path_example9, subset_example9, reference, out) == 0);
		string expected_output =
			"#syncmer_length\t9\n"
			"#reference_contig\t1\t43\n"
			"syncmer_ID\treference_contig\treference_position\n"
			"1\t1\t2\n"
			"4\t1\t32\n";
		REQUIRE(read_file(out) == expected_output);
	}

	SUBCASE("shared candidate next to a non-unique syncmer in a non-reference haplotype") {
		// SPEC: anchors §Anchor definition (candidate: listed in the subset and total_count == haplotypes); §T4
		// small_repeats: 3 occurs once in seq.fa and once in seq2.fa (candidate); 8 occurs twice in
		// seq2.fa and is therefore not listed (subset = histogram output REPEATS_SYNCMERS).
		string repeats = data_path("small_repeats.1path");
		string tsv = write_subset("anchors_repeats_subset.tsv", REPEATS_SYNCMERS);
		string expected_anchors =
			"syncmer_ID\treference_contig\treference_position\n"
			"3\t1\t2\n";
		SUBCASE("seq.fa as reference") {
			string out = output_path("anchors_repeats_seq.tsv");
			string reference = "seq.fa";
			REQUIRE(compute_syncmer_anchors_from_paths(repeats, tsv, reference, out) == 0);
			string expected_output =
				"#syncmer_length\t9\n"
				"#reference_contig\t1\t17\n"
				"#reference_contig\t2\t13\n"
				+ expected_anchors;
			REQUIRE(read_file(out) == expected_output);
		}
		SUBCASE("seq2.fa as reference") {
			string out = output_path("anchors_repeats_seq2.tsv");
			string reference = "seq2.fa";
			REQUIRE(compute_syncmer_anchors_from_paths(repeats, tsv, reference, out) == 0);
			string expected_output =
				"#syncmer_length\t9\n"
				"#reference_contig\t1\t17\n"
				"#reference_contig\t2\t15\n"
				+ expected_anchors;
			REQUIRE(read_file(out) == expected_output);
		}
	}

	// SPEC-GAP: a candidate missing from a non-reference haplotype, or occurring there more than once
	// (subset file inconsistent with the graph): the spec only requires an error for the reference.
	// SPEC-GAP: duplicate or negative IDs and a missing/wrong header line in the subset file: not covered by the spec.
	// SPEC-GAP: whether a (partial) output file is left behind on error: not covered by the spec.
	// SPEC-GAP: the summary printed to cerr (T1) can't be checked here (stderr is not captured).
}

static const string SMALL_SYNCMERS =
	"syncmer_ID\ttotal_count\n"
	"1\t0\n" "2\t0\n" "3\t1\n" "4\t1\n" "5\t1\n" "6\t1\n"
	"7\t1\n" "8\t1\n" "9\t1\n" "10\t1\n" "11\t1\n";
static const string SMALL_HISTOGRAM = "0\t2\n" "1\t9\n" "2\t0\n";

static const string REPEATS_HISTOGRAM = "0\t4\n" "1\t5\n" "2\t1\n";

static const string SMALL_DISTANCES =
	"source_id\tdistance\tcount\n"
	"1\t13\t1\n" "1\t11\t1\n" "1\t4\t1\n" "1\t2\t1\n"
	"2\t12\t1\n" "2\t11\t1\n" "2\t2\t4\n" "2\t1\t1\n";

static const string SMALL_DISTANCES_EMPTY_SUBSET =
	"source_id\tdistance\tcount\n"
	"1\t17\t1\n" "1\t13\t1\n"
	"2\t17\t1\n" "2\t15\t1\n";

static const string START_AT_ZERO_DISTANCES =
	"source_id\tdistance\tcount\n"
	"1\t13\t1\n" "1\t11\t1\n" "1\t6\t1\n"
	"2\t12\t1\n" "2\t11\t1\n" "2\t2\t4\n" "2\t1\t1\n";

static map<long long, long long> total_length_per_source(const string& filename) {
	map<long long, long long> totals;
	istringstream in(read_file(filename));
	string header;
	getline(in, header);
	long long source, distance, count;
	while (in >> source >> distance >> count) totals[source] += distance * count;
	return totals;
}

TEST_CASE("Test syncmerstats::get_max: khash file without t lines.") {
	string filename = data_path("small_no_t_lines.1khash");
	CHECK_THROWS_WITH_AS(get_max(filename), "Error: khash file does not contain any t lines.", runtime_error);
}

TEST_CASE("Test syncmerstats::compute_syncmer_stats_from_paths") {
	string path = data_path("small.1path");
	string khash = data_path("small.1khash");

	SUBCASE("sample files") {
		string out = output_path("stats_paths");
		REQUIRE(compute_syncmer_stats_from_paths(path, khash, out) == 0);
		CHECK(read_file(out + "_syncmers.tsv") == SMALL_SYNCMERS);
		CHECK(read_file(out + "_histogram.tsv") == SMALL_HISTOGRAM);
	}

	SUBCASE("shared and non-unique syncmers") {
		string repeats = data_path("small_repeats.1path");
		string out = output_path("stats_paths_repeats");
		REQUIRE(compute_syncmer_stats_from_paths(repeats, khash, out) == 0);
		CHECK(read_file(out + "_syncmers.tsv") == REPEATS_SYNCMERS);
		CHECK(read_file(out + "_histogram.tsv") == REPEATS_HISTOGRAM);
	}

	SUBCASE("missing path file") {
		string missing = data_path("non-existent.1path");
		string out = output_path("stats_paths_missing_path");
		CHECK(compute_syncmer_stats_from_paths(missing, khash, out) == 1);
	}

	SUBCASE("missing khash file") {
		string missing = data_path("non-existent.1khash");
		string out = output_path("stats_paths_missing_khash");
		CHECK(compute_syncmer_stats_from_paths(path, missing, out) == 1);
	}

	SUBCASE("paths not ordered by source file") {
		string unordered = data_path("small_unordered.1path");
		string out = output_path("stats_paths_unordered");
		CHECK(compute_syncmer_stats_from_paths(unordered, khash, out) == 1);
	}

	SUBCASE("output file cannot be created") {
		string out = output_path("non-existent-dir/stats");
		CHECK(compute_syncmer_stats_from_paths(path, khash, out) == 1);
	}
}

TEST_CASE("Test syncmerstats::compute_syncmer_stats_from_gbwt") {
	string gbwt = data_path("small.1gbwt");
	string khash = data_path("small.1khash");

	SUBCASE("sample files give the same result as the path version") {
		string out = output_path("stats_gbwt");
		REQUIRE(compute_syncmer_stats_from_gbwt(gbwt, khash, out) == 0);
		CHECK(read_file(out + "_syncmers.tsv") == SMALL_SYNCMERS);
		CHECK(read_file(out + "_histogram.tsv") == SMALL_HISTOGRAM);
	}

	SUBCASE("missing gbwt file") {
		string missing = data_path("non-existent.1gbwt");
		string out = output_path("stats_gbwt_missing");
		CHECK(compute_syncmer_stats_from_gbwt(missing, khash, out) == 1);
	}

	SUBCASE("missing khash file") {
		string missing = data_path("non-existent.1khash");
		string out = output_path("stats_gbwt_missing_khash");
		CHECK(compute_syncmer_stats_from_gbwt(gbwt, missing, out) == 1);
	}

	SUBCASE("output file cannot be created") {
		string out = output_path("non-existent-dir/stats");
		CHECK(compute_syncmer_stats_from_gbwt(gbwt, khash, out) == 1);
	}
}

TEST_CASE("Test syncmerstats::compute_syncmer_distances_from_paths") {
	string path = data_path("small.1path");
	string khash = data_path("small.1khash");
	string subset = data_path("small_subset.tsv");

	SUBCASE("sample files") {
		string out = output_path("distances.tsv");
		REQUIRE(compute_syncmer_distances_from_paths(path, khash, subset, out) == 0);
		CHECK(read_file(out) == SMALL_DISTANCES);
	}

	SUBCASE("pieces of each source file add up to its total path length") {
		string out = output_path("distances_totals.tsv");
		REQUIRE(compute_syncmer_distances_from_paths(path, khash, subset, out) == 0);
		map<long long, long long> totals = total_length_per_source(out);
		CHECK(totals.size() == 2);
		CHECK(totals[1] == 17 + 13);
		CHECK(totals[2] == 17 + 15);
	}

	SUBCASE("empty syncmer set: every path is a single piece") {
		string empty = data_path("small_subset_empty.tsv");
		string out = output_path("distances_empty_set.tsv");
		REQUIRE(compute_syncmer_distances_from_paths(path, khash, empty, out) == 0);
		CHECK(read_file(out) == SMALL_DISTANCES_EMPTY_SUBSET);
	}

	SUBCASE("no piece before a syncmer at position 0") {
		string zero = data_path("small_start_at_zero.1path");
		string out = output_path("distances_start_at_zero.tsv");
		REQUIRE(compute_syncmer_distances_from_paths(zero, khash, subset, out) == 0);
		CHECK(read_file(out) == START_AT_ZERO_DISTANCES);
	}

	SUBCASE("paths not ordered by source file") {
		string unordered = data_path("small_unordered.1path");
		string out = output_path("distances_unordered.tsv");
		CHECK(compute_syncmer_distances_from_paths(unordered, khash, subset, out) == 1);
	}

	SUBCASE("o line without preceding P line") {
		string broken = data_path("small_o_without_p.1path");
		string out = output_path("distances_o_without_p.tsv");
		CHECK(compute_syncmer_distances_from_paths(broken, khash, subset, out) == 1);
	}

	SUBCASE("missing path file") {
		string missing = data_path("non-existent.1path");
		string out = output_path("distances_missing_path.tsv");
		CHECK(compute_syncmer_distances_from_paths(missing, khash, subset, out) == 1);
	}

	SUBCASE("missing khash file") {
		string missing = data_path("non-existent.1khash");
		string out = output_path("distances_missing_khash.tsv");
		CHECK(compute_syncmer_distances_from_paths(path, missing, subset, out) == 1);
	}

	SUBCASE("missing syncmer set file") {
		string missing = data_path("non-existent.tsv");
		string out = output_path("distances_missing_set.tsv");
		CHECK(compute_syncmer_distances_from_paths(path, khash, missing, out) == 1);
	}

	SUBCASE("syncmer ID larger than number of syncmers") {
		string invalid = data_path("small_subset_invalid.tsv");
		string out = output_path("distances_invalid_set.tsv");
		CHECK(compute_syncmer_distances_from_paths(path, khash, invalid, out) == 1);
	}

	SUBCASE("o line without preceding z line") {
		string broken = data_path("small_o_without_z.1path");
		string out = output_path("distances_o_without_z.tsv");
		CHECK(compute_syncmer_distances_from_paths(broken, khash, subset, out) == 1);
	}

	SUBCASE("output file cannot be created") {
		string out = output_path("non-existent-dir/distances.tsv");
		CHECK(compute_syncmer_distances_from_paths(path, khash, subset, out) == 1);
	}
}

// small.1path has no I lines, so its paths are addressed by their 1-based "sequence number in
// file" (the third field of the P line). small_with_names.1path is the same data but with an I
// line (sequence name) added to each path - see tests/data/README.md. Both fixtures share the
// same syncmer content, so expected outputs below apply to whichever fixture matches the region.
//
//  seq.fa  (source 1), path 1/"chr1" (len 17): z = 3, -4, -5 ; o = 2, 4, 6
//  seq.fa  (source 1), path 2/"chr2" (len 13): z = -6        ; o = 2
//  seq2.fa (source 2), path 1/"chr1" (len 17): z = -7, -8, -9; o = 2, 4, 6
//  seq2.fa (source 2), path 2/"chr2" (len 15): z = -10, 11   ; o = 2, 3
//
// small_subset.tsv contains syncmers 3, 5, 7, 8, 9, 10, 11 (all with count 1); syncmers 4, 6
// are not in the subset even though they lie on these paths.
// SPEC-GAP: the spec says to "error" but not how (return 1 vs. throw). All error cases below assume
// a return value of 1, like the other compute_* functions.
// SPEC-GAP: the spec does not say whether the syncmer_ID column is signed. The signed z-line ID
// (e.g. -5) is assumed, since §Orientation uses the signed ID for the sequence lookup and the
// unsigned ID only for the subset/count lookup.
TEST_CASE("Test syncmerstats::compute_syncmer_query_from_paths") {
	string path = data_path("small.1path");
	string named = data_path("small_with_names.1path");
	string khash = data_path("small.1khash");
	string subset = data_path("small_subset.tsv");
	string counts = data_path("small_subset_counts.tsv");
	string seqfa = "seq.fa";
	string seq2fa = "seq2.fa";

	SUBCASE("index-based addressing on a file with no I lines; forward and reverse orientation") {
		// SPEC: query §Sequence identification; §Orientation; §What
		// covers: happy path via index fallback, forward-traversed syncmer 3, reverse-traversed syncmer 5
		string out = output_path("query_index_based.tsv");
		string region = "1:0-17";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"3\t2\t1\tggctcgcta\n"
			"-5\t6\t1\tcgctacgat\n");
	}

	SUBCASE("name-based addressing on a file with I lines; all syncmers reverse-traversed") {
		// SPEC: query §Sequence identification; §Orientation
		string out = output_path("query_named.tsv");
		string region = "chr1:0-17";
		REQUIRE(compute_syncmer_query_from_paths(named, khash, subset, seq2fa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"-7\t2\t1\tgcctcgctt\n"
			"-8\t4\t1\tctcgcttcg\n"
			"-9\t6\t1\tcgcttcgat\n");
	}

	SUBCASE("the same sequence name on a different source file resolves to a different path") {
		// SPEC: query §Constraints/Must (fasta filename → source_id; seqid matched among candidate paths)
		string out = output_path("query_named_other_source.tsv");
		string region = "chr1:0-17";
		REQUIRE(compute_syncmer_query_from_paths(named, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"3\t2\t1\tggctcgcta\n"
			"-5\t6\t1\tcgctacgat\n");
	}

	SUBCASE("region before any syncmer on the path: header-only output") {
		// SPEC: query §Constraints/Must (0-based half-open region); §T4
		string out = output_path("query_before.tsv");
		string region = "1:0-1";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) == "syncmer_ID\tposition\tcount\tsequence\n");
	}

	SUBCASE("region after all syncmers on the path: header-only output") {
		// SPEC: query §Constraints/Must (0-based half-open region); §T4
		string out = output_path("query_after.tsv");
		string region = "1:7-17";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) == "syncmer_ID\tposition\tcount\tsequence\n");
	}

	SUBCASE("syncmer inside the region but absent from the subset file is excluded") {
		// SPEC: query §Constraints/Must (subset file required); §T1
		// syncmer 4 sits at position 4 on path 1, inside [3,5), but is not in small_subset.tsv
		string out = output_path("query_not_in_subset.tsv");
		string region = "1:3-5";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) == "syncmer_ID\tposition\tcount\tsequence\n");
	}

	SUBCASE("unknown fasta filename") {
		// SPEC: query §T1 (error listing available filenames)
		string out = output_path("query_unknown_fasta.tsv");
		string region = "1:0-17";
		string unknown_fasta = "doesnotexist.fa";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, unknown_fasta, region, out) == 1);
	}

	SUBCASE("unknown sequence index on a file with no I lines") {
		// SPEC: query §T1 (error if no path matches)
		string out = output_path("query_unknown_index.tsv");
		string region = "99:0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("unknown sequence name on a file with I lines") {
		// SPEC: query §T1 (error if no path matches)
		string out = output_path("query_unknown_name.tsv");
		string region = "chrX:0-17";
		CHECK(compute_syncmer_query_from_paths(named, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("non-numeric seqid against a file with no I lines") {
		// SPEC: query §Sequence identification (error: no names, index required)
		string out = output_path("query_non_numeric_seqid.tsv");
		string region = "chr1:0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: missing colon") {
		// SPEC: query §T1 (error on malformed input or start >= end)
		string out = output_path("query_malformed_colon.tsv");
		string region = "0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: non-integer start") {
		// SPEC: query §T1 (error on malformed input or start >= end)
		string out = output_path("query_malformed_start.tsv");
		string region = "1:abc-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: start >= end") {
		// SPEC: query §T1 (error on malformed input or start >= end)
		string out = output_path("query_malformed_order.tsv");
		string region = "1:17-5";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("missing path file") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed, like the other compute_* functions.
		string missing = data_path("non-existent.1path");
		string out = output_path("query_missing_path.tsv");
		string region = "1:0-17";
		CHECK(compute_syncmer_query_from_paths(missing, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("missing khash file") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed, like the other compute_* functions.
		string missing = data_path("non-existent.1khash");
		string out = output_path("query_missing_khash.tsv");
		string region = "1:0-17";
		CHECK(compute_syncmer_query_from_paths(path, missing, subset, seqfa, region, out) == 1);
	}

	SUBCASE("missing syncmer set file") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed, like the other compute_* functions.
		string missing = data_path("non-existent.tsv");
		string out = output_path("query_missing_set.tsv");
		string region = "1:0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, missing, seqfa, region, out) == 1);
	}

	SUBCASE("output file cannot be created") {
		// SPEC-GAP: the spec does not say what happens when an input/output file can't be opened. Return value 1 is assumed, like the other compute_* functions.
		string out = output_path("non-existent-dir/query.tsv");
		string region = "1:0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("index-based addressing of the second sequence; forward syncmer on source 2") {
		// SPEC: query §Sequence identification (index = P-line sequence number, not "first path"); §Orientation
		string out = output_path("query_index_2.tsv");
		string region = "2:0-15";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seq2fa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"-10\t2\t1\tgcgcgttgg\n"
			"11\t3\t1\tcgcgttggc\n");
	}

	SUBCASE("name-based addressing of the second sequence") {
		// SPEC: query §Sequence identification (I-line name match)
		string out = output_path("query_named_chr2.tsv");
		string region = "chr2:0-15";
		REQUIRE(compute_syncmer_query_from_paths(named, khash, subset, seq2fa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"-10\t2\t1\tgcgcgttgg\n"
			"11\t3\t1\tcgcgttggc\n");
	}

	SUBCASE("named path whose only syncmer is not in the subset: header-only output") {
		// SPEC: query §What; §T1 (only syncmers in the subset are written)
		string out = output_path("query_named_no_subset.tsv");
		string region = "chr2:0-13";
		REQUIRE(compute_syncmer_query_from_paths(named, khash, subset, seqfa, region, out) == 0);
		CHECK(read_file(out) == "syncmer_ID\tposition\tcount\tsequence\n");
	}

	SUBCASE("half-open region: start inclusive, end exclusive") {
		// SPEC: query §Constraints/Must (included iff start <= p < end)
		SUBCASE("[2,6): syncmer at 2 included, syncmer at 6 excluded") {
			string out = output_path("query_boundary_2_6.tsv");
			string region = "1:2-6";
			REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
			CHECK(read_file(out) ==
				"syncmer_ID\tposition\tcount\tsequence\n"
				"3\t2\t1\tggctcgcta\n");
		}
		SUBCASE("[2,3): single-base region on a syncmer") {
			string out = output_path("query_boundary_2_3.tsv");
			string region = "1:2-3";
			REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
			CHECK(read_file(out) ==
				"syncmer_ID\tposition\tcount\tsequence\n"
				"3\t2\t1\tggctcgcta\n");
		}
		SUBCASE("[6,7): syncmer at the start is included") {
			string out = output_path("query_boundary_6_7.tsv");
			string region = "1:6-7";
			REQUIRE(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 0);
			CHECK(read_file(out) ==
				"syncmer_ID\tposition\tcount\tsequence\n"
				"-5\t6\t1\tcgctacgat\n");
		}
	}

	SUBCASE("count column is taken from the subset file, looked up by unsigned ID") {
		// SPEC: query §Orientation (abs(sync_id) for the subset/count lookup); §T1 (sync_id -> count)
		string out = output_path("query_counts.tsv");
		string region = "1:0-17";
		REQUIRE(compute_syncmer_query_from_paths(path, khash, counts, seqfa, region, out) == 0);
		CHECK(read_file(out) ==
			"syncmer_ID\tposition\tcount\tsequence\n"
			"3\t2\t2\tggctcgcta\n"
			"-5\t6\t4\tcgctacgat\n");
	}

	SUBCASE("index given for a file with I lines does not match") {
		// SPEC: query §Sequence identification (with an I line, only the name matches)
		string out = output_path("query_index_on_named.tsv");
		string region = "1:0-17";
		CHECK(compute_syncmer_query_from_paths(named, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("sequence index 0 is not a positive integer") {
		// SPEC: query §Sequence identification (seqid must parse as a positive integer)
		string out = output_path("query_index_0.tsv");
		string region = "0:0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: start == end") {
		// SPEC: query §T1 (error on start >= end)
		string out = output_path("query_malformed_equal.tsv");
		string region = "1:5-5";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: missing dash") {
		// SPEC: query §T1 (error on malformed input)
		string out = output_path("query_malformed_dash.tsv");
		string region = "1:017";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: non-integer end") {
		// SPEC: query §T1 (error on malformed input)
		string out = output_path("query_malformed_end.tsv");
		string region = "1:0-abc";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	SUBCASE("malformed region: empty seqid") {
		// SPEC: query §T1 (error on malformed input)
		string out = output_path("query_malformed_seqid.tsv");
		string region = ":0-17";
		CHECK(compute_syncmer_query_from_paths(path, khash, subset, seqfa, region, out) == 1);
	}

	// SPEC-GAP: region end beyond the path length (e.g. "1:0-1000"): not covered by the spec (error or clamp?).
	// SPEC-GAP: seqid containing ':' and integer forms like "+1" / "01": parsing not covered by the spec.
	// SPEC-GAP: two paths with the same I-line name in the same source file: the spec assumes "the one matching path".
	// SPEC-GAP: whether a (partial) output file is left behind on error: not covered by the spec.
	// SPEC-GAP: the "clear error" message for a missing name/index can't be checked here (stderr is not captured).
}
