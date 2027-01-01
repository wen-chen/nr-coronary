"""Minimal reader for UCSC .2bit genome files (random access only).

Layout: magic 0x1A412743, version, sequence count, reserved; then an index of names and offsets.
Bases are packed 4 per byte, high bits first (T=0, C=1, A=2, G=3).
"""
import struct, numpy as np
_B = np.array(list('TCAG'), dtype='U1')

class TwoBit:
    def __init__(self, path):
        self.f = open(path, 'rb')
        magic, = struct.unpack('<I', self.f.read(4))
        if magic != 0x1A412743:
            self.f.seek(0); magic, = struct.unpack('>I', self.f.read(4))
            if magic != 0x1A412743: raise ValueError('not a 2bit file')
            self.e = '>'
        else: self.e = '<'
        ver, n, res = struct.unpack(self.e+'III', self.f.read(12))
        self.index = {}
        for _ in range(n):
            ns, = struct.unpack('B', self.f.read(1))
            name = self.f.read(ns).decode()
            off, = struct.unpack(self.e+'I', self.f.read(4))
            self.index[name] = off
        self._hdr = {}

    def _header(self, chrom):
        if chrom in self._hdr: return self._hdr[chrom]
        f = self.f; f.seek(self.index[chrom])
        dnaSize, nBlockCount = struct.unpack(self.e+'II', f.read(8))
        nStarts = np.frombuffer(f.read(4*nBlockCount), dtype=self.e+'u4')
        nSizes  = np.frombuffer(f.read(4*nBlockCount), dtype=self.e+'u4')
        mBlockCount, = struct.unpack(self.e+'I', f.read(4))
        f.seek(8*mBlockCount, 1)          # skip soft-mask blocks
        f.seek(4, 1)                      # reserved
        dnaOff = f.tell()
        h = (dnaSize, nStarts, nSizes, dnaOff)
        self._hdr[chrom] = h
        return h

    def seq(self, chrom, start, end):
        """Upper-case sequence of the 0-based half-open interval [start, end)."""
        if chrom not in self.index: return None
        dnaSize, nStarts, nSizes, dnaOff = self._header(chrom)
        start = max(0, start); end = min(end, dnaSize)
        if end <= start: return ''
        b0, b1 = start//4, (end-1)//4
        self.f.seek(dnaOff + b0)
        raw = np.frombuffer(self.f.read(b1-b0+1), dtype=np.uint8)
        # 4 bases per byte, high bits first
        codes = np.empty(raw.size*4, dtype=np.uint8)
        codes[0::4] = (raw >> 6) & 3; codes[1::4] = (raw >> 4) & 3
        codes[2::4] = (raw >> 2) & 3; codes[3::4] = raw & 3
        off = start - b0*4
        codes = codes[off:off+(end-start)]
        s = _B[codes]
        # runs of N
        if nStarts.size:
            ov = np.where((nStarts < end) & (nStarts+nSizes > start))[0]
            for i in ov:
                a = max(int(nStarts[i]), start) - start
                b = min(int(nStarts[i])+int(nSizes[i]), end) - start
                s[a:b] = 'N'
        return ''.join(s.tolist())
