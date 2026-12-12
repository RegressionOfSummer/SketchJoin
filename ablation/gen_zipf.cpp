// Generate a Zipf(alpha) stream of 4-byte keys in random order (same format as dataset/zipf).
// Build: g++ -O3 -std=c++17 -I../src/include gen_zipf.cpp -o gen_zipf
// Usage: ./gen_zipf alpha num_items domain seed out.dat
#include "MurmurHash.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

int main(int argc, char** argv) {
	if (argc < 6) {
		fprintf(stderr, "usage: %s alpha num_items domain seed out.dat\n", argv[0]);
		return 1;
	}
	double alpha = atof(argv[1]);
	long S = atol(argv[2]);
	int N = atoi(argv[3]);
	unsigned seed = (unsigned)atol(argv[4]);
	std::vector<double> cdf(N);
	double c = 0;
	for (int i = 0; i < N; i++) cdf[i] = (c += pow(i + 1.0, -alpha));
	for (auto& x : cdf) x /= c;
	std::mt19937_64 rng(seed);
	std::uniform_real_distribution<double> U(0, 1);
	FILE* f = fopen(argv[5], "wb");
	std::vector<unsigned> buf;
	buf.reserve(1 << 20);
	for (long i = 0; i < S; i++) {
		unsigned rank = std::lower_bound(cdf.begin(), cdf.end(), U(rng)) - cdf.begin();
		buf.push_back((unsigned)MurmurHash32(&rank, 4, seed));
		if (buf.size() == buf.capacity()) fwrite(buf.data(), 4, buf.size(), f), buf.clear();
	}
	fwrite(buf.data(), 4, buf.size(), f);
	fclose(f);
	return 0;
}
