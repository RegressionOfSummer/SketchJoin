// Convert a CAIDA anonymized trace (raw-IP pcap, optionally gzipped) into the
// 13-byte record format of CAIDA.dat: srcIP(4) dstIP(4) sport(2) dport(2) proto(1),
// all fields kept in network byte order as they appear in the packet.
// Non-IPv4 packets are skipped; ports are zero for non-TCP/UDP packets.
//
// Build: g++ -O2 -o pcap2dat pcap2dat.cpp -lz
// Usage: ./pcap2dat out.dat in1.pcap.gz [in2.pcap.gz ...]
#include <zlib.h>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <vector>

static bool read_all(gzFile f, void* buf, unsigned n) {
	return gzread(f, buf, n) == (int)n;
}

int main(int argc, char** argv) {
	if (argc < 3) {
		fprintf(stderr, "usage: %s out.dat in.pcap[.gz]...\n", argv[0]);
		return 1;
	}
	FILE* out = fopen(argv[1], "wb");
	if (!out) { perror("open output"); return 1; }
	std::vector<unsigned char> pkt(1 << 18);
	unsigned long long written = 0, skipped = 0;
	for (int a = 2; a < argc; a++) {
		gzFile f = gzopen(argv[a], "rb");
		if (!f) { fprintf(stderr, "cannot open %s\n", argv[a]); return 1; }
		gzbuffer(f, 1 << 20);
		unsigned char gh[24];
		if (!read_all(f, gh, 24)) { fprintf(stderr, "short header %s\n", argv[a]); return 1; }
		uint32_t magic; memcpy(&magic, gh, 4);
		bool swap = (magic == 0xd4c3b2a1 || magic == 0x4d3cb2a1);
		if (!swap && magic != 0xa1b2c3d4 && magic != 0xa1b23c4d) {
			fprintf(stderr, "not a pcap file: %s\n", argv[a]); return 1;
		}
		auto rd32 = [&](const unsigned char* p) {
			uint32_t v; memcpy(&v, p, 4);
			return swap ? __builtin_bswap32(v) : v;
		};
		uint32_t linktype = rd32(gh + 20);
		unsigned l2 = 0;
		if (linktype == 1) l2 = 14;               // Ethernet
		else if (linktype != 101 && linktype != 228 && linktype != 12) {
			fprintf(stderr, "unsupported linktype %u\n", linktype); return 1;
		}
		unsigned char rh[16];
		while (read_all(f, rh, 16)) {
			uint32_t caplen = rd32(rh + 8);
			if (caplen > pkt.size()) pkt.resize(caplen);
			if (!read_all(f, pkt.data(), caplen)) break;
			if (caplen < l2 + 20) { skipped++; continue; }
			const unsigned char* ip = pkt.data() + l2;
			if ((ip[0] >> 4) != 4) { skipped++; continue; }
			unsigned ihl = (ip[0] & 15) * 4;
			unsigned char rec[13] = {0};
			memcpy(rec, ip + 12, 8);
			rec[12] = ip[9];
			bool first_frag = ((ip[6] & 0x1f) | ip[7]) == 0;
			if ((ip[9] == 6 || ip[9] == 17) && first_frag && caplen >= l2 + ihl + 4)
				memcpy(rec + 8, ip + ihl, 4);
			fwrite(rec, 1, 13, out);
			written++;
		}
		gzclose(f);
		fprintf(stderr, "%s done, total %llu records, %llu skipped\n", argv[a], written, skipped);
	}
	fclose(out);
	return 0;
}
