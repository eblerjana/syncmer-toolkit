#include <iostream>
#include <fstream>
#include <sstream>
#include <cassert>
#include <map>
#include <algorithm>
#include <unordered_map>
#include "syncmerstats.hpp"

#include "syng_wrapper.hpp"

using namespace std;

static char *schemaText =
  "1 3 def 1 0               schema for SyncmerSet\n"
  ".\n"
  "P 5 khash                 KMER HASH\n"
  "S 7 syncset               SYNCMER SET\n"
  "D h 3 3 INT 3 INT 3 INT   k, w, seed for the seqhash: for syncs k = |smer|, w+k = |syncmer|\n"
  "O t 3 3 INT 3 INT 3 INT   max, len, dim for KmerHash table\n"
  "D S 1 3 DNA               packed sequences aligned to 64-bit boundaries\n" 
  "D L 1 8 INT_LIST          locations in the table\n"
  "D C 1 8 INT_LIST          kmer counts\n"
  "D M 1 6 STRING            maximum count in any input - (1..127)\n";


struct SyncmerInfo {
	long long int index = -1;
	bool is_reverse = false;
	long long int contig_idx = -1; // index into the list of reference contig names
	long long int position = -1;

	void print() const {
		cerr << "SyncmerInfo\t" << "index: " << index << "\t is_reverse: " << is_reverse << "\tcontig_idx: " << contig_idx << "\tposition: " << position << "\t";
	}
};


void increase_syncmer_count(vector<int32_t>& counts, size_t position) {
	if (counts[position] < 0) {
		// non unique, don't add.
		return;
	} else {
		counts[position] += 1;
	}	
}

void visit(int32_t& node, vector<int32_t>& counts, unordered_set<long long int>& seen) {
	long long int sync_id = abs(node);
	if (seen.find(sync_id) != seen.end()) {
		counts[sync_id] = -1;
	} else {
		increase_syncmer_count(counts, sync_id);
		seen.insert(sync_id);
	}
}

long long int get_max(string& khash_filename) {
	OneSchema *syn_schema = oneSchemaCreateFromText(schemaText);
	OneFile* of = oneFileOpenRead(khash_filename.data(), syn_schema, "syncset", 1);
	if (!of) {
		oneSchemaDestroy(syn_schema);
		throw runtime_error("Error: could not open khash file.");
	}

	bool line_read = oneReadLine(of);
	long long int maxVal = 0;
	while (line_read) {
		if (of->lineType == 't') {
			maxVal = oneInt(of, 0);
			oneFileClose(of);
			oneSchemaDestroy(syn_schema);
			return maxVal;
		}
		line_read = oneReadLine(of);
	}
	oneFileClose(of);
	oneSchemaDestroy(syn_schema);
	throw runtime_error("Error: khash file does not contain any t lines.");
}

int compute_syncmer_stats_from_paths (string& pathfile_path, string& khashfile_path, string& outfile_path) {

	// read the 1path file
	cerr << "Creating schema ..." << endl;
	OneSchema *schema = oneSchemaCreateFromText (syngSchemaText);

	cerr << "Opening path file for reading ..." << endl;
	OneFile* ipath = oneFileOpenRead(pathfile_path.data(), schema, "path", 1);

	if (!ipath) {
		cerr << "Error: could not open 1path file." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	// read the khash file to look up syncmer counts
	cerr << "Get max syncmer count from khash file ..." << endl;
	long long int nSyncmers;
	try {
		nSyncmers = get_max(khashfile_path);
	} catch (const runtime_error& e) {
		cerr << e.what();
		oneSchemaDestroy(schema);
		oneFileClose(ipath);
		return 1;
	}

	cerr << "Initialize the syncmer count vector ..." << endl;
	// keep a count for each syncmer. Entries of -1 indicate non-unique syncmers
	vector<int32_t> counts(nSyncmers + 1, 0);

	cerr << "Reading the path file line by line ..." << endl;
	// use this as a template: https://github.com/richarddurbin/syng/blob/main/syngpath2gbwt.c
	bool line_read = oneReadLine(ipath);
	int64_t source_id = 0;
	// nodes seen in a file so far
	unordered_set<long long int> seen;

	while(line_read) {
		switch (ipath->lineType) {
			case 'P': {
				// get source file index from P lines
				int64_t new_source_id = oneInt(ipath, 1);
				if (new_source_id != source_id) {
					if (source_id % 50 == 0) cerr << "Start reading paths from file " << new_source_id << " ..." << endl;
					if (new_source_id != source_id + 1) {
						cerr << source_id << " " << new_source_id << endl;
						cerr << "Error: paths in input file are not ordered." << endl;
						oneSchemaDestroy(schema);
						oneFileClose(ipath);
						return 1;
					}
					// source file changed, therefore reset set of seen elements
					seen.clear(); 
					source_id = new_source_id;
				}
				break;
			}
			case 'z': {
				// from z lines, get list of syncmer nodes traversed by path
				long long int n_sync = oneLen(ipath);
				long long int* syncs = oneIntList(ipath);
				// iterate all syncmer nodes
				for (long long int i = 0; i < n_sync; ++i) {
					long long int sync_id = std::abs(syncs[i]);
					if (seen.find(sync_id) != seen.end()) {
						// set global count to -1, syncmer is not unique
						counts[sync_id] = -1;
					} else {
						// update global count
						increase_syncmer_count(counts, sync_id);
						// mark node as seen
						seen.insert(sync_id);
					}
				}
				break;
			}
			default:
				break;
		}
		line_read = oneReadLine(ipath);
	}

	cerr << "Close open files and destroy schema ..." << endl;
	oneFileClose(ipath);
	oneSchemaDestroy(schema);

	cerr << "Write syncmer counts ..." << endl;
	// write out unique syncmers and their total counts	
	ofstream outfile;
	outfile.open(outfile_path + "_syncmers.tsv");
	if (!outfile.good()) {
		cerr << "Error: output file " << outfile_path << "_syncmers.tsv cannot be created." << endl;
		return 1;
	}

	cerr << "Write syncmer histogram ... " << endl;
	// write header and prepare lines for syncmers not covered by any file
	size_t total_unique = 0;
	outfile << "syncmer_ID\ttotal_count" << endl;

	// record how often each count (0,1,...,maxfile_ID) was seen
	vector<uint32_t> histogram(source_id + 1, 0);

	// write counts for each syncmer
	for (size_t sync_id = 1; sync_id < counts.size(); ++sync_id) {
		// do not output syncmers that are not unique
		if (counts[sync_id] < 0) continue;
		// look up syncmer sequence
		total_unique += 1;
		outfile << sync_id << "\t" << counts[sync_id] << endl;
		assert (counts[sync_id] < histogram.size());		
		histogram[counts[sync_id]] += 1;
	}
	outfile.close();

	// write out the histogram file as well
	outfile.open(outfile_path + "_histogram.tsv");
 	if (!outfile.good()) {
		cerr << "Error: output file " << outfile_path << "_histogram.tsv cannot be created." << endl;
		return 1;
	}
	for (size_t i = 0; i < histogram.size(); ++i) {
		outfile << i << "\t" << histogram[i] << endl;
	}
	outfile.close();

	cerr << "Wrote syncmer statistics to " << outfile_path << endl;
	cerr << "Total syncmers:\t" << nSyncmers << endl;
	cerr << "Total unique syncmers:\t" << total_unique << endl;
	return 0;
}

int compute_syncmer_stats_from_gbwt (string& gbwtfile_path, string& khashfile_path, string& outfile_path) {
	
	// read the gbwt file
	cerr << "Creating schema ..." << endl;
	OneSchema *schema = oneSchemaCreateFromText (syngSchemaText);

	cerr << "Opening GBWT file for reading ..." << endl;
	OneFile* ofGBWT = oneFileOpenRead(gbwtfile_path.data(), schema, "gbwt", 1);
	
	if (!ofGBWT) {
		cerr << "Error: could not open gbwt file." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	cerr << "Creating sync BWT object ..." << endl;
	SyngBWT* sgb = syngBWTread(ofGBWT);
	oneFileClose(ofGBWT);

	if (!sgb) {
		cerr << "Error: coult not read GBWT from file " << gbwtfile_path << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	cerr << "Re-opening GBWT file for reading ..." << endl;
	// reopen the file here again to be on the safe side (because we don't know what effect GBWT construction had on of GBWT)
	OneFile* ofPZ = oneFileOpenRead(gbwtfile_path.data(), schema, "gbwt", 1);

	if (!ofPZ) {
		cerr << "Error: could not re-open gbwt file." << endl;
		oneSchemaDestroy(schema);
		syngBWTdestroy(sgb);
		return 1;
	}

	// parse the P and Z lines to keep track of each paths source ID (which would otherwise be lost)
	struct PathStart {int32_t startNode; long long int j0; };
	vector<PathStart> starts;
	vector<int64_t> sourceFiles;
	int64_t source_id = 0;

	cerr << "Reading GBWT file line-by-line ..."  << endl;
	bool line_read = oneReadLine(ofPZ);

	while(line_read && ofPZ->lineType != 'V') {
		switch (ofPZ->lineType) {
			case 'P' : {
				long long int new_source_id = oneInt(ofPZ, 1);
		  		if (new_source_id != source_id) {
					if (new_source_id != source_id + 1) {
						cerr << "Error: paths in input file are not ordered." << endl;
						oneSchemaDestroy(schema);
						oneFileClose(ofPZ);
						syngBWTdestroy(sgb);
						return 1;
					}
					source_id = new_source_id;
				}
				break;
			} case 'Z': {
				long long int start_node = oneInt(ofPZ, 0);
				long long int j0 = oneInt(ofPZ, 2);
				PathStart path;
				path.startNode = start_node;
				path.j0 = j0;
				starts.push_back(path);
				sourceFiles.push_back(source_id);
				break;
			}
			default: break;
		}
		oneReadLine(ofPZ);
	}
	oneFileClose(ofPZ);
	oneSchemaDestroy(schema);

	cerr << "Read max number of syncmers from khash file ..." << endl;
	long long int nSyncmers;
	try {
		nSyncmers = get_max(khashfile_path);
	} catch (const runtime_error& e) {
		cerr << e.what();
		syngBWTdestroy(sgb);
		return 1;
	}

	cerr << "Initializing the syncmer count vector ..." << endl;
	// keep a count for each syncmer. Entries of -1 indicate non-unique syncmers
	vector<int32_t> counts(nSyncmers + 1, 0);

	// nodes seen in a file so far
	unordered_set<long long int> seen;

	// traverse the paths through the GBWT
	int64_t current_file = -1;

	cerr << "Traversing the paths through the GBWT ..." << endl;
	for (size_t i = 0; i < starts.size(); ++i) {
		if (sourceFiles[i] != current_file) {
			// entering next file
			seen.clear();
			current_file = sourceFiles[i];
		}

		// visit the start node of the path
		visit(starts[i].startNode, counts, seen);

		cerr << "Traverse path starting at: " << starts[i].startNode << endl;
		// traverse the rest of the path, starting from the start node
		SyngBWTpath *sbp = syngBWTpathStartOld(sgb, starts[i].startNode, starts[i].j0);

		int32_t nextNode; uint32_t offset;
		while (syngBWTpathNext(sbp, &nextNode, &offset)) {
			visit(nextNode, counts, seen);
		}
		syngBWTpathDestroy(sbp);
	}	
	syngBWTdestroy(sgb);

	cerr << "Writing results to output file ..." << endl;
	// write out unique syncmers and their total counts
	ofstream outfile;
	outfile.open(outfile_path + "_syncmers.tsv");
	if (!outfile.good()) {
		cerr << "Error: output file " << outfile_path << "_syncmers.tsv cannot be created." << endl;
		return 1;
	}

	// write header and prepare lines for syncmers not covered by any file
	size_t total_unique = 0;
	outfile << "syncmer_ID\ttotal_count" << endl;

	// record how often each count (0,1,...,maxfile_ID) was seen
	vector<uint32_t> histogram(source_id + 1, 0);

	// write counts for each syncmer
	for (size_t sync_id = 1; sync_id < counts.size(); ++sync_id) {
		// do not output syncmers that are not unique
		if (counts[sync_id] < 0) continue;
		// look up syncmer sequence
		total_unique += 1;
		outfile << sync_id << "\t" << counts[sync_id] << endl;
		assert (counts[sync_id] < histogram.size());		
		histogram[counts[sync_id]] += 1;
	}
	outfile.close();

	cerr << "Write histogram file ..." << endl;
	// write out the histogram file as well
	outfile.open(outfile_path + "_histogram.tsv");
 	if (!outfile.good()) {
		cerr << "Error: output file " << outfile_path << "_histogram.tsv cannot be created." << endl;
		return 1;
	}
	for (size_t i = 0; i < histogram.size(); ++i) {
		outfile << i << "\t" << histogram[i] << endl;
	}
	outfile.close();

	cerr << "Wrote syncmer statistics to " << outfile_path << endl;
	cerr << "Total syncmers:\t" << nSyncmers << endl;
	cerr << "Total unique syncmers:\t" << total_unique << endl;
	return 0;
}


int compute_syncmer_distances_from_paths (string& pathfile_path, string& khashfile_path, string& syncmerset_path, string& outfile_path) {

	cerr << "Creating schema ..." << endl;
	OneSchema *schema = oneSchemaCreateFromText (syngSchemaText);

	cerr << "Opening path file for reading ..." << endl;
	OneFile* ipath = oneFileOpenRead(pathfile_path.data(), schema, "path", 1);

	if (!ipath) {
		cerr << "Error: could not open 1path file." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	// read the khash file to look up syncmer count
	cerr << "Get max syncmer count from khash file ..." << endl;
	long long int nSyncmers;
	try {
		nSyncmers = get_max(khashfile_path);
	} catch (const runtime_error& e) {
		cerr << e.what();
		oneSchemaDestroy(schema);
		oneFileClose(ipath);
		return 1;
	}

	// initialize syncmer vector indicating presence/absence of a syncmer in given set
	vector<bool> is_present(nSyncmers+1, false);

	// parse the provided syncmer list
	cerr << "Read the provided syncmer list ..." << endl;
	ifstream infile;
	infile.open(syncmerset_path);
	if (!infile.good()) {
		cerr << "Error: file " << syncmerset_path << " cannot be opened." << endl;
		oneSchemaDestroy(schema);
		oneFileClose(ipath);
		return 1;
	}

	string line;
	while (getline(infile, line)) {
		stringstream ss(line);
		string sync_id_str;
		long long int sync_id = -1;
		if (getline(ss, sync_id_str, '\t')) {
			if (sync_id_str.rfind("syncmer_ID", 0) == 0) {
				// header line, continue.
				continue;
			}
			stringstream ss_sync (sync_id_str);
			ss_sync >> sync_id;
			// mark this element
			if ((sync_id < 1) || (sync_id > nSyncmers)) {
				cerr << "Error: encountered syncmer ID that is larger than the number of synmcers." << endl;
				oneSchemaDestroy(schema);
				oneFileClose(ipath);
				infile.close();
				return 1;

			}

			is_present[sync_id] = true;
		}
	}
	infile.close();

	// parse the ipath file and store the z and c lines
	cerr << "Read the path file line by line ..." << endl;
	bool line_read = oneReadLine(ipath);

	// current z line
	long long int n_sync = 0;
	long long int n_lens = 0;
	long long int* syncs = nullptr;
	long long int* positions = nullptr;

	ofstream outfile;
	outfile.open(outfile_path);
	if (!outfile.good()) {
		cerr << "Error: output file cannot be opened." << endl;
		oneSchemaDestroy(schema);
		oneFileClose(ipath);
		return 1;
	}

	// header
	outfile << "source_id\tdistance\tcount\n";

	long long int path_len = -1;
	long long int source_id = -1;

	// histogram of distances for the current source file (over all its paths)
	map<long long int, unsigned long long int, greater<long long int>> hist;

	// writes the histogram of the current source file and clears it
	auto flush_hist = [&]() {
		for (auto& [d, c] : hist) outfile << source_id << "\t" << d << "\t" << c << "\n";
		hist.clear();
	};

	while(line_read) {
		switch(ipath->lineType) {
			case 'P': {
				// get source file number from the P line
				long long int new_source_id = oneInt(ipath, 1);
				if (new_source_id != source_id) {
					if (new_source_id < source_id) {
						cerr << "Error: paths in input file are not ordered by source file." << endl;
						oneSchemaDestroy(schema);
						oneFileClose(ipath);
						outfile.close();
						return 1;
					}
					// finish previous source file before switching
					if (source_id != -1) flush_hist();
					source_id = new_source_id;
				}
				path_len = oneInt(ipath, 0);
				break;
			}
			case 'z': {
				n_sync = oneLen(ipath);
				syncs = oneIntList(ipath);
				break;
			}
			case 'o': {
				n_lens = oneLen(ipath);
				positions = oneIntList(ipath);
				
				// o line should always come after the z line.
				if ((syncs == nullptr) || (n_sync != n_lens)) {
					cerr << "Error: no matching z line read before this o line." << endl;
					oneSchemaDestroy(schema);
					oneFileClose(ipath);
					outfile.close();
					return 1;
				}
				
				// keep track of position of previous syncmer
				long long int prev_pos = -1;

				if (path_len < 0) {
					cerr << "Error: no P line read before the o line." << endl;
					oneSchemaDestroy(schema);
					oneFileClose(ipath);
					outfile.close();
					return 1;
				}

				// iterate through syncmers on current path
				for (long long int i = 0; i < n_sync; ++i) {
					long long int sync_id = std::abs(syncs[i]);
					long long int pos = std::abs(positions[i]);

					// check if current syncmer is in subset
					if (sync_id >= is_present.size()) {
						cerr << "Error: syncmer ID is out of bounds." << endl;
						oneSchemaDestroy(schema);
						oneFileClose(ipath);
						outfile.close();
						return 1;
					}

					if (is_present[sync_id]) {
						// syncmer is in subset, so record its distance to previous syncmer
						if (prev_pos == -1) {
							if (pos > 0) ++hist[pos];
						} else {
							++hist[pos - prev_pos];
						}
						prev_pos = pos;
					}
				}

				// make sure to capture piece after last syncmer all the way to the end
				long long tail = (prev_pos == -1) ? path_len : path_len - prev_pos;
				if (tail > 0) ++hist[tail];

				path_len = -1;
				n_sync = 0;
				syncs = nullptr;
				break;
			}
			default: break;
		}
		line_read = oneReadLine(ipath);
	}

	cerr << "Close open files and destroy schema ..." << endl;
	// write the histogram of the last source file
	if (source_id != -1) flush_hist();
	outfile.close();
	oneFileClose(ipath);
	oneSchemaDestroy(schema);
	return 0;
}


int compute_syncmer_query_from_paths (string& pathfile_path, string& khashfile_path, string& syncmerset_path, string& fasta_filename, string& region, string& outfile_path) {

	// parses a string strictly as an integer: fails if empty or if any trailing characters remain
	auto parse_int_strict = [](const string& s, long long int& val) -> bool {
		if (s.empty()) return false;
		try {
			size_t pos;
			val = stoll(s, &pos);
			return pos == s.size();
		} catch (...) {
			return false;
		}
	};

	// parse region: <seqid>:<start>-<end>
	cerr << "Parsing region ..." << endl;
	size_t colon_pos = region.find(':');
	size_t dash_pos = (colon_pos == string::npos) ? string::npos : region.find('-', colon_pos + 1);
	if (colon_pos == string::npos || colon_pos == 0 || dash_pos == string::npos) {
		cerr << "Error: region must be of the form <seqid>:<start>-<end>." << endl;
		return 1;
	}

	string seqid = region.substr(0, colon_pos);
	long long int start = -1, end = -1;
	if (!parse_int_strict(region.substr(colon_pos + 1, dash_pos - colon_pos - 1), start) ||
	    !parse_int_strict(region.substr(dash_pos + 1), end)) {
		cerr << "Error: region start and end must be integers." << endl;
		return 1;
	}
	if (start < 0 || end < 0 || start >= end) {
		cerr << "Error: region start must be >= 0 and less than end." << endl;
		return 1;
	}

	long long int seqid_as_index = -1;
	bool seqid_is_int = parse_int_strict(seqid, seqid_as_index);

	// open the path file
	cerr << "Opening path file for reading ..." << endl;
	OneSchema *schema = oneSchemaCreateFromText (syngSchemaText);
	OneFile* ipath = oneFileOpenRead(pathfile_path.data(), schema, "path", 1);
	if (!ipath) {
		cerr << "Error: could not open 1path file." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	// resolve the fasta filename to a source_id via the embedded reference list
	cerr << "Resolving fasta filename against the 1path file's source references ..." << endl;
	long long int wanted_source_id = -1;
	int n_refs = oneReferenceCount(ipath);
	for (int i = 0; i < n_refs; ++i) {
		if (fasta_filename == ipath->reference[i].filename) {
			wanted_source_id = ipath->reference[i].count;
			break;
		}
	}
	if (wanted_source_id < 0) {
		cerr << "Error: fasta file " << fasta_filename << " not found among the source files recorded in the 1path file. Available files:" << endl;
		for (int i = 0; i < n_refs; ++i) {
			cerr << "\t" << ipath->reference[i].filename << endl;
		}
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}

	// open the khash file and load the actual syncmer sequences
	cerr << "Loading syncmer sequences from khash file ..." << endl;
	OneSchema *khash_schema = oneSchemaCreateFromText (schemaText);
	OneFile* okhash = oneFileOpenRead(khashfile_path.data(), khash_schema, "khash", 1);
	if (!okhash) {
		cerr << "Error: could not open 1khash file." << endl;
		oneSchemaDestroy(khash_schema);
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}
	// kmerHashReadOneFile() uses oneGoto('t', 1) to jump straight to the 't' line, but that
	// relies on a binary index entry that is not written for singleton object line types
	// (only one 't' line ever exists) - so we scan to it sequentially instead, the same way
	// get_max() above already does, and then replicate the rest of kmerHashReadOneFile's logic.
	bool t_line_read = oneReadLine(okhash);
	while (t_line_read && okhash->lineType != 't') {
		t_line_read = oneReadLine(okhash);
	}
	if (!t_line_read) {
		cerr << "Error: khash file does not contain any t lines." << endl;
		oneFileClose(okhash);
		oneSchemaDestroy(khash_schema);
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}

	KmerHash* kh = kmerHashCreate((U64) 1 << oneInt(okhash, 2), (int) oneInt(okhash, 1));
	kh->max = oneInt(okhash, 0);
	U64* dna = kh->pack + kh->plen; // packseq(kh, 1): first slot is reserved, syncmer ids are 1-based
	while (oneReadLine(okhash) && okhash->lineType == 'S') {
		memcpy(dna, oneDNA2bit(okhash), oneLen(okhash) >> 2);
		dna += oneLen(okhash) >> 5;
	}
	oneFileClose(okhash);
	oneSchemaDestroy(khash_schema);
	long long int nSyncmers = kh->max;

	// parse the unique-syncmer subset file into a dense count lookup; -1 means "not in subset"
	cerr << "Reading the unique syncmer subset file ..." << endl;
	vector<long long int> sync_count(nSyncmers + 1, -1);
	ifstream infile;
	infile.open(syncmerset_path);
	if (!infile.good()) {
		cerr << "Error: file " << syncmerset_path << " cannot be opened." << endl;
		kmerHashDestroy(kh);
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}

	string line;
	while (getline(infile, line)) {
		stringstream ss(line);
		string sync_id_str;
		if (!getline(ss, sync_id_str, '\t')) continue;
		if (sync_id_str.rfind("syncmer_ID", 0) == 0) continue; // header line

		long long int sync_id = -1;
		{ stringstream ss_sync(sync_id_str); ss_sync >> sync_id; }
		if ((sync_id < 1) || (sync_id > nSyncmers)) {
			cerr << "Error: encountered syncmer ID that is larger than the number of syncmers." << endl;
			infile.close();
			kmerHashDestroy(kh);
			oneFileClose(ipath);
			oneSchemaDestroy(schema);
			return 1;
		}

		string count_str;
		long long int count = 0;
		if (getline(ss, count_str, '\t')) {
			stringstream ss_count(count_str);
			ss_count >> count;
		}
		sync_count[sync_id] = count;
	}
	infile.close();

	// open the output file
	ofstream outfile;
	outfile.open(outfile_path);
	if (!outfile.good()) {
		cerr << "Error: output file cannot be opened." << endl;
		kmerHashDestroy(kh);
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}
	outfile << "syncmer_ID\tposition\tcount\tsequence\n";

	// scan the path file for the one path matching wanted_source_id and seqid
	cerr << "Scanning the path file for the matching sequence ..." << endl;
	bool line_read = oneReadLine(ipath);

	long long int cur_source = -1;
	long long int cur_seq_idx = -1;
	bool is_target = false;
	bool has_name_this_path = false;
	bool any_names_for_source = false;
	bool done = false;

	long long int n_sync = 0;
	long long int n_lens = 0;
	long long int* syncs = nullptr;
	long long int* positions = nullptr;

	while (line_read && !done) {
		switch (ipath->lineType) {
			case 'P': {
				cur_source = oneInt(ipath, 1);
				cur_seq_idx = oneInt(ipath, 2);
				is_target = false;
				has_name_this_path = false;
				syncs = nullptr;
				break;
			}
			case 'I': {
				if (cur_source == wanted_source_id) {
					has_name_this_path = true;
					any_names_for_source = true;
					string name(oneString(ipath), oneLen(ipath));
					if (name == seqid) is_target = true;
				}
				break;
			}
			case 'z': {
				n_sync = oneLen(ipath);
				syncs = oneIntList(ipath);
				if ((cur_source == wanted_source_id) && !is_target && !has_name_this_path &&
				    seqid_is_int && (seqid_as_index == cur_seq_idx)) {
					is_target = true;
				}
				break;
			}
			case 'o': {
				n_lens = oneLen(ipath);
				positions = oneIntList(ipath);

				if ((syncs == nullptr) || (n_sync != n_lens)) {
					cerr << "Error: no matching z line read before this o line." << endl;
					outfile.close();
					kmerHashDestroy(kh);
					oneFileClose(ipath);
					oneSchemaDestroy(schema);
					return 1;
				}

				if (is_target) {
					for (long long int i = 0; i < n_sync; ++i) {
						long long int signed_id = syncs[i];
						long long int sync_id = std::abs(signed_id);
						long long int pos = std::abs(positions[i]);

						if ((pos < start) || (pos >= end)) continue;
						if ((sync_id >= (long long int) sync_count.size()) || (sync_count[sync_id] < 0)) continue;

						char* seq = kmerHashSeq(kh, signed_id, nullptr);
						outfile << signed_id << "\t" << pos << "\t" << sync_count[sync_id] << "\t" << seq << "\n";
					}
					done = true;
				}
				break;
			}
			default:
				break;
		}
		if (!done) line_read = oneReadLine(ipath);
	}

	outfile.close();
	kmerHashDestroy(kh);
	oneFileClose(ipath);
	oneSchemaDestroy(schema);

	if (!done) {
		if (!any_names_for_source) {
			if (!seqid_is_int) {
				cerr << "Error: the 1path file has no stored sequence names (no I lines) for this source file; "
				     << "seqid must be given as a 1-based sequence index, but '" << seqid << "' is not a valid integer." << endl;
			} else {
				cerr << "Error: no sequence with index " << seqid_as_index << " found for fasta file " << fasta_filename
				     << " (this 1path file has no stored sequence names)." << endl;
			}
		} else {
			cerr << "Error: no sequence named '" << seqid << "' found for fasta file " << fasta_filename << "." << endl;
		}
		return 1;
	}

	cerr << "Wrote syncmer query results to " << outfile_path << endl;
	return 0;
}


int compute_syncmer_anchors_from_paths (string& pathfile_path, string& syncmerset_path, string& fasta_filename, string& outfile_path) {

	// parses a string strictly as an integer: fails if empty or if any trailing characters remain
	auto parse_int_strict = [](const string& s, long long int& val) -> bool {
		if (s.empty()) return false;
		try {
			size_t pos;
			val = stoll(s, &pos);
			return pos == s.size();
		} catch (...) {
			return false;
		}
	};

	ofstream outfile;
	outfile.open(outfile_path);
	if (!outfile.good()) {
		cerr << "Error output file cannot be opened." << endl;
		return 1;
	}

	// open the path file
	cerr << "Opening path file for reading reference paths..." << endl;
	OneSchema *schema = oneSchemaCreateFromText (syngSchemaText);
	OneFile* ipath = oneFileOpenRead(pathfile_path.data(), schema, "path", 1);
	if (!ipath) {
		cerr << "Error: could not open 1path file." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	// resolve the fasta filename to a source_id via the embedded reference list
	cerr << "Resolving fasta filename against the 1path file's source references ..." << endl;
	long long int reference_source_id = -1;
	int n_refs = oneReferenceCount(ipath);
	for (int i = 0; i < n_refs; ++i) {
		if (fasta_filename == ipath->reference[i].filename) {
			reference_source_id = ipath->reference[i].count;
			break;
		}
	}
	if (reference_source_id < 0) {
		cerr << "Error: fasta file " << fasta_filename << " not found among the source files recorded in the 1path file. Available files:" << endl;
		for (int i = 0; i < n_refs; ++i) {
			cerr << "\t" << ipath->reference[i].filename << endl;
		}
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}
	
	// parse the unique-syncmer subset file. Keep track of all syncmers present in all haplotypes
	cerr << "Reading the unique syncmer subset file ..." << endl;
	unordered_map<long long int, SyncmerInfo> unique_syncmers;
	long long int max_candidate_id = 0;
	ifstream infile;
	infile.open(syncmerset_path);
	if (!infile.good()) {
		cerr << "Error: file " << syncmerset_path << " cannot be opened." << endl;
		oneFileClose(ipath);
		oneSchemaDestroy(schema);
		return 1;
	}

	string line;
	while (getline(infile, line)) {
		stringstream ss(line);
		string sync_id_str;
		if (!getline(ss, sync_id_str, '\t')) continue;
		if (sync_id_str.rfind("syncmer_ID", 0) == 0) continue; // header line

		long long int sync_id = -1;
		string count_str;
		long long int count = 0;
		if (!parse_int_strict(sync_id_str, sync_id) || (sync_id < 1) ||
		    !getline(ss, count_str, '\t') || !parse_int_strict(count_str, count)) {
			cerr << "Error: malformed line in " << syncmerset_path << ": " << line << endl;
			infile.close();
			oneFileClose(ipath);
			oneSchemaDestroy(schema);
			return 1;
		}

		// only keep syncmers present in all haplotypes
		if (count == n_refs) {
			unique_syncmers[sync_id] = SyncmerInfo();
			max_candidate_id = max(max_candidate_id, sync_id);
		}
	}
	infile.close();
	cerr << "Read " << unique_syncmers.size() << " unique syncmers present in all haplotypes. " << endl;

	// bit vector marking candidates, so that most syncmers on the paths (non-candidates) are rejected without a hash lookup
	vector<bool> is_candidate(max_candidate_id + 1, false);
	for (const auto& entry : unique_syncmers) {
		is_candidate[entry.first] = true;
	}

	// returns the candidate info for an (unsigned) syncmer ID, or nullptr if it is not a candidate
	auto find_candidate = [&](long long int sync_id) -> SyncmerInfo* {
		if ((sync_id > max_candidate_id) || !is_candidate[sync_id]) return nullptr;
		return &unique_syncmers.find(sync_id)->second;
	};


	/* 
	* Step 1: parse all paths corresponding to the reference haplotype.
	* 	  Stores reference syncmers, their positions, orientations and
	* 	  contig names in the above initialized unique_syncmers map.
	*/

	// stores syncmers in order of their indices
	vector<long long int> reference_syncmers_to_index;
	reference_syncmers_to_index.reserve(unique_syncmers.size());

	// names of the reference contigs, in the order they appear in the path file
	vector<string> contig_names;
	// lengths of the reference contigs in bp, parallel to contig_names
	vector<long long int> contig_lengths;
	// syncmer length (k + w), read from the h line of the path file
	long long int syncmer_length = -1;

	// scan the path file for all paths of the reference haplotype
	cerr << "Scanning the path file for all reference paths ..." << endl;
	bool line_read = oneReadLine(ipath);

	long long int cur_source = -1;
	long long int cur_seq_idx = -1;
	bool is_target = false;

	long long int n_sync = 0;
	long long int n_lens = 0;
	long long int* syncs = nullptr;
	long long int* positions = nullptr;

	while (line_read) {
		switch (ipath->lineType) {
			case 'h': {
				// syng parameters k, w, seed: the syncmer length is k + w
				syncmer_length = oneInt(ipath, 0) + oneInt(ipath, 1);
				break;
			}
			case 'P': {
				cur_source = oneInt(ipath, 1);
				is_target = (cur_source == reference_source_id);
				cur_seq_idx = oneInt(ipath, 2);
				if (is_target) {
					// contig name defaults to the sequence number in file, replaced if the path has an I line
					contig_names.push_back(to_string(cur_seq_idx));
					contig_lengths.push_back(oneInt(ipath, 0));
				}
				syncs = nullptr;
				break;
			}
			case 'I': {
				if (is_target) {
					contig_names.back() = string(oneString(ipath), oneLen(ipath));
				}
				break;
			}
			case 'z': {
				n_sync = oneLen(ipath);
				syncs = oneIntList(ipath);
				break;
			}
			case 'o': {
				n_lens = oneLen(ipath);
				positions = oneIntList(ipath);

				if ((syncs == nullptr) || (n_sync != n_lens)) {
					cerr << "Error: no matching z line read before this o line." << endl;
					oneFileClose(ipath);
					oneSchemaDestroy(schema);
					return 1;
				}

				if (is_target) {
					for (long long int i = 0; i < n_sync; ++i) {
						long long int sync_id = std::abs(syncs[i]);
						SyncmerInfo* info = find_candidate(sync_id);
						if (info == nullptr) continue;
						if (info->index != -1) {
							cerr << "Error: syncmer " << sync_id << " occurs more than once in the reference haplotype, but is listed as unique in " << syncmerset_path << "." << endl;
							oneFileClose(ipath);
							oneSchemaDestroy(schema);
							return 1;
						}
						info->index = reference_syncmers_to_index.size();
						info->is_reverse = (syncs[i] < 0);
						info->contig_idx = contig_names.size() - 1;
						info->position = positions[i];
						reference_syncmers_to_index.push_back(sync_id);
					}
				}
				break;
			}
			default:
				break;
		}
		line_read = oneReadLine(ipath);
	}

	// close file here before reading it a second time, just to be sure.
	oneFileClose(ipath);
	oneSchemaDestroy(schema);

	if (syncmer_length < 0) {
		cerr << "Error: path file does not contain an h line, cannot determine the syncmer length." << endl;
		return 1;
	}

	// candidates not found on the reference (only possible if the syncmer file does not match the graph)
	if (reference_syncmers_to_index.size() != unique_syncmers.size()) {
		cerr << "Error: " << unique_syncmers.size() - reference_syncmers_to_index.size() << " syncmers present in all haplotypes according to " << syncmerset_path << " were not found on the reference haplotype." << endl;
		return 1;
	}

	// initialize anchors to all candidates on the reference, indexed by their reference index
	vector<bool> anchors(reference_syncmers_to_index.size(), true);


	/*
	 * Step 2: Parse all other haplotypes and determine anchors.
	 *
	 * */


	// open the path file again, to parse all non-reference haplotype paths
	cerr << "Opening path file for reading non-reference paths ..." << endl;
	schema = oneSchemaCreateFromText (syngSchemaText);
	ipath = oneFileOpenRead(pathfile_path.data(), schema, "path", 1);
	if (!ipath) {
		cerr << "Error: could not open 1path file a second time." << endl;
		oneSchemaDestroy(schema);
		return 1;
	}

	cerr << "Scanning the path file for all non-reference paths ..." << endl;
	line_read = oneReadLine(ipath);
	cur_source = -1;
	cur_seq_idx = -1;
	is_target = false;
	syncs = nullptr;
	n_lens = 0;
	n_sync = 0;

	while(line_read) {
		switch (ipath->lineType) {
			case 'P': {
				cur_source = oneInt(ipath, 1);
				is_target = (cur_source != reference_source_id);
				cur_seq_idx = oneInt(ipath, 2);
				syncs = nullptr;
				break;
			}
			case 'z': {
				n_sync = oneLen(ipath);
				syncs = oneIntList(ipath);
				break;
			}
			case 'o': {
				n_lens = oneLen(ipath);

				if ((syncs == nullptr) || (n_sync != n_lens)) {
					cerr << "Error: no matching z line read before this o line." << endl;
					oneFileClose(ipath);
					oneSchemaDestroy(schema);
					return 1;
				}

				if (is_target) {
					// path sequence, with unique syncmers translated to reference indices
					vector<long long int> haplotype_indices;
					haplotype_indices.reserve(n_sync);
					vector<bool> orientations_match;
					orientations_match.reserve(n_sync);
					long long int same_orientation = 0;
					long long int different_orientation = 0;

					/* (1) first pass of the haplotype, count the number of candidate syncmers with
					* the same and different orientations compared to reference.
					* Then, reverse the haplotype if more syncmers have a different orientation
					*/
					
					for (long long int i = 0; i < n_sync; ++i) {
						long long int syncmer_id = std::abs(syncs[i]);
						bool is_reversed = (syncs[i] < 0);
						SyncmerInfo* info = find_candidate(syncmer_id);

						// check if this syncmer is part of the unique syncmer set
						if (info == nullptr) continue;

						// check if orientation same as in reference path
						if (is_reversed == info->is_reverse) {
							same_orientation += 1;
						} else {
							different_orientation += 1;
						}

						haplotype_indices.push_back(info->index);
						orientations_match.push_back(is_reversed == info->is_reverse);
					}

					// reverse the haplotype if orientations do not match and remove syncmers
					// with different orientations from anchors list
					bool reverse_haplotype = (different_orientation > same_orientation);
					if (reverse_haplotype) {
						cerr << "Reversing path " << cur_seq_idx << " in source file " << cur_source << endl;
						std::reverse(haplotype_indices.begin(), haplotype_indices.end());
						std::reverse(orientations_match.begin(), orientations_match.end());
					}
					
					for (size_t i = 0; i < haplotype_indices.size(); ++i) {
						if (orientations_match[i] == reverse_haplotype) anchors[haplotype_indices[i]] = false;
					}


					/*
					 * (2) Iterate haplotype (unique syncmer space) and compute running max (from left) and
					 * min (from right). All positions where min[i] == max[i] are anchor points for this 
					 * haplotype, all others can be removed from current anchor list.
					 * */

					cerr << "Determine anchors for path " << cur_seq_idx << " in source file " << cur_source << endl;
					vector<long long int> maxima(haplotype_indices.size());
					for (size_t i = 0; i < haplotype_indices.size(); ++i) {
						// handle first element
						if (i == 0) {
							maxima[i] = haplotype_indices[i]; 
						} else {
							maxima[i] = std::max(maxima[i-1], haplotype_indices[i]);
						}
					}

					if (haplotype_indices.size() > 0) {
						long long int cur_idx = haplotype_indices.size() - 1;
						long long int cur_min = haplotype_indices[cur_idx];

						for (auto iter = haplotype_indices.rbegin(); iter != haplotype_indices.rend(); ++iter) {
							cur_min = std::min(cur_min, *iter);
							bool is_anchor = ((haplotype_indices[cur_idx] == cur_min) && (haplotype_indices[cur_idx] == maxima[cur_idx]));
							if (!is_anchor) {
								anchors[haplotype_indices[cur_idx]] = false;
							}
							cur_idx -= 1;
						}
					}
				}
				break;
			}
			default:
				break;
		}
		line_read  = oneReadLine(ipath);
	}

	oneFileClose(ipath);
	oneSchemaDestroy(schema);

	/*
	 * (3) Output the list of anchors that are remaining with some additional information
	 * relative to the reference haplotypes.
	 */

	cerr << "Writing anchors to output file ..." << endl;

	// metadata lines: syncmer length and all reference contigs (also those without anchors) with their lengths
	outfile << "#syncmer_length\t" << syncmer_length << "\n";
	for (size_t i = 0; i < contig_names.size(); ++i) {
		outfile << "#reference_contig\t" << contig_names[i] << "\t" << contig_lengths[i] << "\n";
	}

	outfile << "syncmer_ID\treference_contig\treference_position" << endl;
	long long int n_anchors = 0;
	for (size_t i = 0; i < anchors.size(); ++i) {
		if (anchors[i]) {
			n_anchors += 1;
			// map index back to syncmer
			long long int sync_id = reference_syncmers_to_index[i];
			SyncmerInfo* info = find_candidate(sync_id);
			if (info == nullptr) {
				cerr << "Error: syncmer does not exist." << endl;
				return 1;
			}
			string contig_name = contig_names[info->contig_idx];
			long long int position = info->position;
			if (info->is_reverse) {
				outfile << "-" << sync_id << "\t" << contig_name << "\t" << position << "\n";
			} else {
				outfile << sync_id << "\t" << contig_name << "\t" << position << "\n";
			}
		}
	}
	outfile.close();

	cerr << "Wrote syncmer anchors to " << outfile_path << endl;
	cerr << "Total haplotypes:\t" << n_refs << endl;
	cerr << "Total candidates:\t" << unique_syncmers.size() << endl;
	cerr << "Total anchors:\t" << n_anchors << endl;
	return 0;
}
