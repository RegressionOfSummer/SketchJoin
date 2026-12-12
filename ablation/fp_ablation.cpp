// Ablation of the frequent-part (FP) extension mechanism of SketchJoin.
//
// The medium part (MP) and infrequent part (IFP) follow src/include/SketchJoinver2.h
// (MP: buckets of 8 <id,count> entries with min-eviction to IFP; IFP: Fast-AGMS with
// prime widths, h(x) = x mod w_i and EH3 range-summable signs). The FP is a single-hash
// table of 8-entry buckets whose extension policy is configurable:
//
//   --growth r     extension factor. Integer r uses copy-based extension (bucket b of the
//                  new table is a copy of bucket b mod k of the old one; stale replicas are
//                  reclaimed lazily). Non-integer r rehashes all valid entries.
//   --theta t      extend only when the fraction of full buckets is >= t (0 = extend on
//                  the first full bucket, the released design; >1 = never extend). When a
//                  promoted item does not fit and no extension happens, the smaller of the
//                  incoming item and the bucket minimum is evicted to IFP.
//   --evict x      after every extension, evict the x fraction of valid FP entries with
//                  the smallest counters to IFP.
//
// Memory: --mem bytes are split between MP and IFP as in the released code (half each);
// MP entries are charged 4 bytes (22-bit fingerprint + 10-bit counter), IFP counters
// --ifp_counter_bytes (default 2, i.e., 16-bit counters as in the released code, although
// they are stored as 32-bit integers; the largest |counter| is reported), FP entries 8 bytes.
// The FP is sized separately via --fp_frac or --fp_buckets.
//
// Build: g++ -O3 -march=native -std=c++17 -I../src/include fp_ablation.cpp -o fp_ablation
#include "MurmurHash.h"
#include "utils.h"
#include "xis.h"
#include <immintrin.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;

static const int B = 8;  // entries per bucket in MP and FP

static inline int match8(const uint32_t* ids, uint32_t key) {
	const __m128i item = _mm_set1_epi32((int)key);
	const __m128i* p = (const __m128i*)ids;
	__m128i a = _mm_cmpeq_epi32(item, _mm_loadu_si128(p));
	__m128i b = _mm_cmpeq_epi32(item, _mm_loadu_si128(p + 1));
	int m = _mm_movemask_epi8(_mm_packs_epi32(a, b));
	return m ? (__builtin_ctz((uint32_t)m) >> 1) : -1;
}

struct EvictLog {
	unordered_map<uint32_t, uint64_t> mass;  // id -> evicted count
	uint64_t events = 0, total = 0;
	void add(uint32_t id, uint64_t c) { mass[id] += c; events++; total += c; }
};

struct IFP {
	int d;
	vector<int> width;
	vector<vector<int>> cnt;
	vector<Xi*> xi;
	IFP(int bytes, int d_, const vector<Xi*>& xi_, int counter_bytes) : d(d_), xi(xi_) {
		width = closestPrimes(max(bytes / counter_bytes / d, 3), d);
		for (int i = 0; i < d; i++) cnt.emplace_back(width[i], 0);
	}
	void insert(uint32_t id, int c) {
		for (int i = 0; i < d; i++)
			cnt[i][id % width[i]] += (int)xi[i]->element(id / width[i]) * c;
	}
	double query(uint32_t id) const {
		double r[16];
		for (int i = 0; i < d; i++) {
			int v = cnt[i][id % width[i]];
			r[i] = xi[i]->element(id / width[i]) > 0 ? v : -v;
		}
		sort(r, r + d);
		return d % 2 ? r[d / 2] : (r[d / 2] + r[d / 2 - 1]) / 2;
	}
	int max_abs() const {
		int m = 0;
		for (auto& row : cnt)
			for (int v : row) m = max(m, abs(v));
		return m;
	}
	long double join(const IFP& o) const {
		long double r[16];
		for (int i = 0; i < d; i++) {
			long double s = 0;
			for (int j = 0; j < width[i]; j++) s += (long double)cnt[i][j] * o.cnt[i][j];
			r[i] = s;
		}
		sort(r, r + d);
		return d % 2 ? r[d / 2] : (r[d / 2] + r[d / 2 - 1]) / 2;
	}
};

struct Params {
	int T = 400;
	int ifp_counter_bytes = 2;
	double growth = 2, theta = 0, evict = 0;
};

struct FP;

struct MP {
	int n;
	uint32_t seed;
	vector<uint32_t> id, key;
	MP(int bytes, uint32_t seed_) : seed(seed_) {
		n = max(bytes / 4 / B, 1);
		id.assign((size_t)n * B, 0);
		key.assign((size_t)n * B, 0);
	}
	inline uint32_t home(uint32_t x) const { return (uint32_t)MurmurHash32(&x, 4, seed) % n; }
	uint32_t query(uint32_t x) const {
		size_t b = (size_t)home(x) * B;
		uint32_t r = 0;
		for (int j = 0; j < B; j++)
			if (key[b + j] && id[b + j] == x) r += key[b + j];
		return r;
	}
};

struct FP {
	size_t n;  // number of buckets
	uint32_t seed;
	Params P;
	vector<uint32_t> id, key;
	vector<uint8_t> vcnt;  // valid entries per bucket, maintained only when theta in (0,1]
	size_t full = 0;
	bool track;
	// statistics
	int expansions = 0;
	double pause_max_us = 0, pause_total_us = 0;
	size_t peak_bytes;
	IFP* ifp;
	EvictLog* log;

	FP(size_t n0, uint32_t seed_, const Params& P_, IFP* ifp_, EvictLog* log_)
	    : n(n0), seed(seed_), P(P_), ifp(ifp_), log(log_) {
		id.assign(n * B, 0);
		key.assign(n * B, 0);
		track = P.theta > 0 && P.theta <= 1;
		if (track) vcnt.assign(n, 0);
		peak_bytes = n * B * 8;
	}
	inline uint32_t hv(uint32_t x) const { return (uint32_t)MurmurHash32(&x, 4, seed); }
	inline size_t home(uint32_t x) const { return hv(x) % n; }
	inline bool valid(size_t b, int j) const { return key[b * B + j] && home(id[b * B + j]) == b; }

	// returns pointer to the counter of x if x is resident
	inline uint32_t* find(uint32_t x) {
		size_t b = home(x);
		uint32_t* ids = &id[b * B];
		int j = match8(ids, x);
		if (j < 0) return nullptr;
		if (!key[b * B + j]) {
			for (j = j + 1; j < B; j++)
				if (ids[j] == x && key[b * B + j]) return &key[b * B + j];
			return nullptr;
		}
		return &key[b * B + j];
	}
	uint32_t query(uint32_t x) {
		uint32_t* p = find(x);
		return p ? *p : 0;
	}
	void evict_to_ifp(uint32_t x, uint32_t c) {
		ifp->insert(x, (int)c);
		log->add(x, c);
	}
	void recount() {
		vcnt.assign(n, 0);
		full = 0;
		for (size_t b = 0; b < n; b++) {
			int c = 0;
			for (int j = 0; j < B; j++) c += valid(b, j);
			vcnt[b] = c;
			full += (c == B);
		}
	}
	void expand() {
		auto t0 = Clock::now();
		double r = P.growth;
		if (fabs(r - round(r)) < 1e-9) {
			size_t R = (size_t)llround(r), nn = n * R;
			id.resize(nn * B);
			key.resize(nn * B);
			for (size_t c = 1; c < R; c++) {
				memcpy(&id[c * n * B], &id[0], n * B * sizeof(uint32_t));
				memcpy(&key[c * n * B], &key[0], n * B * sizeof(uint32_t));
			}
			n = nn;
		} else {
			vector<uint32_t> oi, ok;
			for (size_t b = 0; b < n; b++)
				for (int j = 0; j < B; j++)
					if (valid(b, j)) oi.push_back(id[b * B + j]), ok.push_back(key[b * B + j]);
			size_t nn = (size_t)ceil(n * r);
			for (;;) {
				vector<uint32_t> ni(nn * B, 0), nk(nn * B, 0);
				vector<uint8_t> fill(nn, 0);
				bool ok_all = true;
				for (size_t e = 0; e < oi.size(); e++) {
					size_t b = hv(oi[e]) % nn;
					if (fill[b] == B) { ok_all = false; break; }
					ni[b * B + fill[b]] = oi[e];
					nk[b * B + fill[b]] = ok[e];
					fill[b]++;
				}
				if (ok_all) { id.swap(ni); key.swap(nk); n = nn; break; }
				nn = (size_t)ceil(nn * r);
			}
		}
		expansions++;
		if (P.evict > 0) evict_smallest(P.evict);
		if (track) recount();
		peak_bytes = max(peak_bytes, n * B * 8);
		double us = chrono::duration<double, micro>(Clock::now() - t0).count();
		pause_max_us = max(pause_max_us, us);
		pause_total_us += us;
	}
	void evict_smallest(double frac) {
		vector<pair<uint32_t, size_t>> v;  // (count, slot)
		for (size_t b = 0; b < n; b++)
			for (int j = 0; j < B; j++)
				if (valid(b, j)) v.push_back({key[b * B + j], b * B + j});
		size_t k = (size_t)floor(v.size() * frac);
		nth_element(v.begin(), v.begin() + min(k, v.size()), v.end());
		for (size_t e = 0; e < k; e++) {
			size_t s = v[e].second;
			evict_to_ifp(id[s], key[s]);
			key[s] = 0;
		}
		// invalidate stale replicas so that they are not mistaken for live entries later
		for (size_t s = 0; s < n * B; s++)
			if (key[s] && home(id[s]) != s / B) key[s] = 0;
	}
	// place a promoted item; it is known not to be resident
	void promote(uint32_t x, uint32_t c) {
		for (;;) {
			size_t b = home(x);
			for (int j = 0; j < B; j++)
				if (!valid(b, j)) {
					id[b * B + j] = x;
					key[b * B + j] = c;
					if (track && ++vcnt[b] == B) full++;
					return;
				}
			bool grow = P.theta <= 0 || (P.theta <= 1 && (double)full / n >= P.theta);
			if (grow) { expand(); continue; }
			int mj = 0;
			for (int j = 1; j < B; j++)
				if (key[b * B + j] < key[b * B + mj]) mj = j;
			if (key[b * B + mj] > c) { evict_to_ifp(x, c); return; }
			evict_to_ifp(id[b * B + mj], key[b * B + mj]);
			id[b * B + mj] = x;
			key[b * B + mj] = c;
			return;
		}
	}
	size_t valid_entries() const {
		size_t c = 0;
		for (size_t b = 0; b < n; b++)
			for (int j = 0; j < B; j++) c += valid(b, j);
		return c;
	}
};

struct SJ {
	Params P;
	IFP ifp;
	MP mp;
	FP fp;
	EvictLog log;
	SJ(int mem, size_t fp_buckets, const Params& P_, uint32_t seed, const vector<Xi*>& xi)
	    : P(P_), ifp(mem - mem / 2, 3, xi, P_.ifp_counter_bytes), mp(mem / 2, seed * 3 + 7),
	      fp(fp_buckets, seed * 2 + 13, P_, &ifp, &log) {}
	inline void insert(uint32_t x) {
		if (uint32_t* p = fp.find(x)) { ++*p; return; }
		size_t b = (size_t)mp.home(x) * B;
		uint32_t* ids = &mp.id[b];
		uint32_t* ks = &mp.key[b];
		int j = match8(ids, x);
		while (j >= 0 && !ks[j]) {  // skip emptied slots that still hold the id
			int k = -1;
			for (int t = j + 1; t < B; t++)
				if (ids[t] == x && ks[t]) { k = t; break; }
			j = k;
		}
		if (j >= 0) {
			if (++ks[j] >= (uint32_t)P.T) {
				fp.promote(x, ks[j]);
				ks[j] = 0;
				ids[j] = 0;
			}
			return;
		}
		int mj = 0;
		for (int t = 0; t < B; t++) {
			if (!ks[t]) { ids[t] = x; ks[t] = 1; return; }
			if (ks[t] < ks[mj]) mj = t;
		}
		ifp.insert(ids[mj], (int)ks[mj]);
		ids[mj] = x;
		ks[mj] = 1;
	}
	double query_mid(uint32_t x) const { return ifp.query(x) + mp.query(x); }
	double query(uint32_t x) { return query_mid(x) + fp.query(x); }
};

long double join(SJ& a, SJ& b) {
	long double re = a.ifp.join(b.ifp);
	for (size_t s = 0; s < a.fp.n * B; s++)
		if (a.fp.valid(s / B, s % B)) re += (long double)a.fp.key[s] * b.query(a.fp.id[s]);
	for (size_t s = 0; s < b.fp.n * B; s++)
		if (b.fp.valid(s / B, s % B)) re += (long double)b.fp.key[s] * a.query_mid(b.fp.id[s]);
	for (size_t s = 0; s < a.mp.id.size(); s++)
		if (a.mp.key[s]) re += (long double)a.mp.key[s] * b.query_mid(a.mp.id[s]);
	for (size_t s = 0; s < b.mp.id.size(); s++)
		if (b.mp.key[s]) re += (long double)b.mp.key[s] * a.ifp.query(b.mp.id[s]);
	return re;
}

struct HH { double pr, rc, f1, aae, are; };

HH heavy_hitters(SJ& s, const vector<pair<uint32_t, uint32_t>>& truth_topk) {
	size_t K = truth_topk.size();
	vector<pair<double, uint32_t>> rep;
	for (size_t i = 0; i < s.fp.n * B; i++)
		if (s.fp.valid(i / B, i % B)) rep.push_back({s.query(s.fp.id[i]), s.fp.id[i]});
	sort(rep.begin(), rep.end(), [](auto& x, auto& y) { return x.first > y.first; });
	if (rep.size() > K) rep.resize(K);
	unordered_set<uint32_t> tk;
	for (auto& p : truth_topk) tk.insert(p.first);
	size_t hit = 0;
	for (auto& p : rep) hit += tk.count(p.second);
	HH h;
	h.pr = rep.empty() ? 0 : (double)hit / rep.size();
	h.rc = (double)hit / K;
	h.f1 = h.pr + h.rc > 0 ? 2 * h.pr * h.rc / (h.pr + h.rc) : 0;
	h.aae = h.are = 0;
	for (auto& p : truth_topk) {
		double e = fabs(s.query(p.first) - (double)p.second);
		h.aae += e;
		h.are += e / p.second;
	}
	h.aae /= K;
	h.are /= K;
	return h;
}

static string getarg(int argc, char** argv, const string& k, const string& def) {
	for (int i = 1; i + 1 < argc; i++)
		if (k == argv[i]) return argv[i + 1];
	return def;
}

int main(int argc, char** argv) {
	string file = getarg(argc, argv, "--file", "");
	int keylen = stoi(getarg(argc, argv, "--keylen", "13"));
	int mem = stoi(getarg(argc, argv, "--mem", "81920"));
	int runs = stoi(getarg(argc, argv, "--runs", "10"));
	int K = stoi(getarg(argc, argv, "--topk", "500"));
	double fp_frac = stod(getarg(argc, argv, "--fp_frac", "0.0625"));
	long fp_buckets_arg = stol(getarg(argc, argv, "--fp_buckets", "0"));
	string tag = getarg(argc, argv, "--tag", "run");
	string out = getarg(argc, argv, "--out", "fp_ablation.csv");
	long max_items = stol(getarg(argc, argv, "--max_items", "0"));
	Params P;
	P.T = stoi(getarg(argc, argv, "--T", "400"));
	P.growth = stod(getarg(argc, argv, "--growth", "2"));
	P.theta = stod(getarg(argc, argv, "--theta", "0"));
	P.evict = stod(getarg(argc, argv, "--evict", "0"));
	P.ifp_counter_bytes = stoi(getarg(argc, argv, "--ifp_counter_bytes", "2"));
	if (file.empty()) { fprintf(stderr, "--file required\n"); return 1; }

	// load: id = first 4 bytes of each record, first half = stream A, second half = B
	vector<uint32_t> items;
	{
		ifstream in(file, ios::binary);
		vector<char> buf(keylen);
		while (in.read(buf.data(), keylen)) {
			uint32_t x;
			memcpy(&x, buf.data(), 4);
			items.push_back(x);
			if (max_items && (long)items.size() >= max_items) break;
		}
	}
	size_t half = items.size() / 2;
	unordered_map<uint32_t, uint64_t> fa, fb;
	for (size_t i = 0; i < items.size(); i++) (i < half ? fa : fb)[items[i]]++;
	long double J = 0;
	for (auto& p : fa) {
		auto it = fb.find(p.first);
		if (it != fb.end()) J += (long double)p.second * it->second;
	}
	auto topk = [&](unordered_map<uint32_t, uint64_t>& f) {
		vector<pair<uint32_t, uint32_t>> v(f.begin(), f.end());
		sort(v.begin(), v.end(), [](auto& x, auto& y) { return x.second > y.second; });
		if ((int)v.size() > K) v.resize(K);
		return v;
	};
	auto tka = topk(fa), tkb = topk(fb);
	size_t heavy_a = 0, heavy_b = 0;
	for (auto& p : fa) heavy_a += p.second >= (uint64_t)P.T;
	for (auto& p : fb) heavy_b += p.second >= (uint64_t)P.T;
	size_t heavy = max(heavy_a, heavy_b);
	size_t fpb = fp_buckets_arg > 0 ? (size_t)fp_buckets_arg
	                                : max<size_t>(1, (size_t)ceil(fp_frac * heavy / B));
	fprintf(stderr,
	        "%s: %zu items, distinct A=%zu B=%zu, heavy(f>=%d) A=%zu B=%zu, J=%.6Le, FP init "
	        "buckets=%zu (%.1fKB)\n",
	        file.c_str(), items.size(), fa.size(), fb.size(), P.T, heavy_a, heavy_b, J, fpb,
	        fpb * B * 8 / 1024.0);

	double s_are = 0, s_pr = 0, s_rc = 0, s_f1 = 0, s_aae = 0, s_hare = 0, s_mops = 0;
	double s_exp = 0, s_pmax = 0, s_ptot = 0, s_fpkb = 0, s_peakkb = 0, s_load = 0;
	double s_ev_top = 0, s_ev_heavy = 0, s_ev_mass = 0, s_ev_events = 0;
	int ifp_max = 0;
	for (int r = 0; r < runs; r++) {
		uint32_t seed = 1000 + 123 * r;
		srand(seed);
		vector<Xi*> xi;
		for (int i = 0; i < 3; i++) {
			unsigned I1 = M_Random_Generate(), I2 = M_Random_Generate();
			xi.push_back(new Xi_EH3(I1, I2));
		}
		SJ a(mem, fpb, P, seed, xi), b(mem, fpb, P, seed, xi);
		auto t0 = Clock::now();
		for (size_t i = 0; i < half; i++) a.insert(items[i]);
		for (size_t i = half; i < items.size(); i++) b.insert(items[i]);
		double sec = chrono::duration<double>(Clock::now() - t0).count();
		long double est = join(a, b);
		ifp_max = max(ifp_max, max(a.ifp.max_abs(), b.ifp.max_abs()));
		s_are += (double)(fabsl(est - J) / J);
		HH ha = heavy_hitters(a, tka), hb = heavy_hitters(b, tkb);
		s_pr += (ha.pr + hb.pr) / 2;
		s_rc += (ha.rc + hb.rc) / 2;
		s_f1 += (ha.f1 + hb.f1) / 2;
		s_aae += (ha.aae + hb.aae) / 2;
		s_hare += (ha.are + hb.are) / 2;
		s_mops += items.size() / sec / 1e6;
		s_exp += (a.fp.expansions + b.fp.expansions) / 2.0;
		s_pmax += max(a.fp.pause_max_us, b.fp.pause_max_us);
		s_ptot += (a.fp.pause_total_us + b.fp.pause_total_us) / 2;
		s_fpkb += (a.fp.n + b.fp.n) * B * 8 / 2.0 / 1024;
		s_peakkb += (a.fp.peak_bytes + b.fp.peak_bytes) / 2.0 / 1024;
		s_load += ((double)a.fp.valid_entries() / (a.fp.n * B) +
		           (double)b.fp.valid_entries() / (b.fp.n * B)) / 2;
		// eviction of true frequent items
		auto rate = [](const EvictLog& L, const vector<pair<uint32_t, uint32_t>>& set) {
			if (set.empty()) return 0.0;
			size_t c = 0;
			for (auto& p : set) c += L.mass.count(p.first);
			return (double)c / set.size();
		};
		auto heavy_set = [&](unordered_map<uint32_t, uint64_t>& f) {
			vector<pair<uint32_t, uint32_t>> v;
			for (auto& p : f)
				if (p.second >= (uint64_t)P.T) v.push_back({p.first, (uint32_t)p.second});
			return v;
		};
		auto hsa = heavy_set(fa), hsb = heavy_set(fb);
		s_ev_top += (rate(a.log, tka) + rate(b.log, tkb)) / 2;
		s_ev_heavy += (rate(a.log, hsa) + rate(b.log, hsb)) / 2;
		s_ev_mass += ((double)a.log.total / half + (double)b.log.total / (items.size() - half)) / 2;
		s_ev_events += (a.log.events + b.log.events) / 2.0;
		for (auto x : xi) delete x;
	}
	double R = runs;
	FILE* fo = fopen(out.c_str(), "a+");
	fseek(fo, 0, SEEK_END);
	if (ftell(fo) == 0)
		fprintf(fo,
		        "tag,file,mem,T,fp_init_buckets,growth,theta,evict,runs,ip_are,hh_pr,hh_rc,hh_f1,"
		        "hh_aae,hh_are,mops,expansions,pause_max_us,pause_total_us,fp_final_kb,"
		        "fp_peak_kb,fp_load,evict_rate_topk,evict_rate_heavy,evict_mass_frac,"
		        "evict_events,ifp_max_abs\n");
	fprintf(fo, "%s,%s,%d,%d,%zu,%g,%g,%g,%d,%.6g,%.4f,%.4f,%.4f,%.4f,%.6f,%.3f,%.2f,%.1f,%.1f,"
	            "%.2f,%.2f,%.4f,%.4f,%.4f,%.6f,%.1f,%d\n",
	        tag.c_str(), file.c_str(), mem, P.T, fpb, P.growth, P.theta, P.evict, runs, s_are / R,
	        s_pr / R, s_rc / R, s_f1 / R, s_aae / R, s_hare / R, s_mops / R, s_exp / R, s_pmax / R,
	        s_ptot / R, s_fpkb / R, s_peakkb / R, s_load / R, s_ev_top / R, s_ev_heavy / R,
	        s_ev_mass / R, s_ev_events / R, ifp_max);
	fclose(fo);
	printf("%-10s g=%-4g th=%-4g x=%-4g | IP-ARE %.3e | HH P %.3f R %.3f F1 %.3f AAE %.1f ARE "
	       "%.4f | %.2f Mops | exp %.1f pause max %.0fus | FP %.1fKB load %.2f | evict top %.3f "
	       "heavy %.3f mass %.4f | IFP max |c| %d\n",
	       tag.c_str(), P.growth, P.theta, P.evict, s_are / R, s_pr / R, s_rc / R, s_f1 / R,
	       s_aae / R, s_hare / R, s_mops / R, s_exp / R, s_pmax / R, s_fpkb / R, s_load / R,
	       s_ev_top / R, s_ev_heavy / R, s_ev_mass / R, ifp_max);
	return 0;
}
