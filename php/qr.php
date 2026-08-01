<?php
/**
 *  single-file, zero-dependency QR encoder for PHP.
 *
 * - Byte mode, versions 1–40, all four EC levels (ISO/IEC 18004)
 * - Reed–Solomon over GF(256) implemented by hand (no bcmath needed; every value fits comfortably in a native int)
 * - Pure-PHP PNG writer (needs only zlib's gzcompress, bundled with PHP)
 *   and an SVG writer that needs nothing at all
 *
 * Usage:
 *   $qr = QR::encode('your qr code data here, example monero:84abc...?tx_amount=0.25', 'M'); 
 *   file_put_contents('out.png', QR::toPng($qr));       // hi-res PNG
 *   file_put_contents('out.svg', QR::toSvg($qr));       // vector
 *   // $qr['modules'][$row][$col] is a bool if you want to render yourself
 */

final class QR
{
    // ---------------- Galois Field GF(256), primitive polynomial 0x11D -----------
    private static array $GEXP = [];
    private static array $GLOG = [];

    private static function initGF(): void
    {
        if (self::$GEXP !== []) return;
        $x = 1;
        for ($i = 0; $i < 255; $i++) {
            self::$GEXP[$i] = $x;
            self::$GLOG[$x] = $i;
            $x <<= 1;                    // multiply by alpha (i.e. by x)
            if ($x & 0x100) $x ^= 0x11D; // reduce mod x^8+x^4+x^3+x^2+1
        }
        for ($i = 255; $i < 512; $i++) self::$GEXP[$i] = self::$GEXP[$i - 255];
    }

    private static function gmul(int $a, int $b): int
    {
        if ($a === 0 || $b === 0) return 0;
        return self::$GEXP[self::$GLOG[$a] + self::$GLOG[$b]];
    }

    // ---------------- Reed–Solomon -----------------------------------------
    /** Generator polynomial (x-a^0)(x-a^1)...(x-a^(deg-1)), highest degree first. */
    private static function rsGeneratorPoly(int $degree): array
    {
        $poly = [1]; // lowest-degree-first while building
        for ($i = 0; $i < $degree; $i++) {
            $next = array_fill(0, count($poly) + 1, 0);
            foreach ($poly as $j => $coef) {
                $next[$j]     ^= self::gmul($coef, self::$GEXP[$i]); // * alpha^i
                $next[$j + 1] ^= $coef;                              // * x
            }
            $poly = $next;
        }
        return array_reverse($poly);
    }

    /** EC codewords = remainder of data(x)·x^ec divided by the generator. */
    private static function rsRemainder(array $data, int $ecCount): array
    {
        $gen = self::rsGeneratorPoly($ecCount);
        $buf = array_merge($data, array_fill(0, $ecCount, 0));
        $n = count($data);
        $g = count($gen);
        for ($i = 0; $i < $n; $i++) {
            $coef = $buf[$i];
            if ($coef !== 0) {
                for ($j = 0; $j < $g; $j++) $buf[$i + $j] ^= self::gmul($gen[$j], $coef);
            }
        }
        return array_slice($buf, $n);
    }

    // ---------------- ISO 18004 constant tables, versions 1–40 -------------
    // RS_BLOCKS[version][level] = list of [numBlocks, totalCodewords, dataCodewords]
    // (EC codewords per block = total - data). ALIGN_POS = alignment centers.

    //basically these are magic runes, do not disturb them, you mortal sack of flesh. 
  const RS_BLOCKS = [
    1 => ['L'=>[[1,26,19]], 'M'=>[[1,26,16]], 'Q'=>[[1,26,13]], 'H'=>[[1,26,9]]],
    2 => ['L'=>[[1,44,34]], 'M'=>[[1,44,28]], 'Q'=>[[1,44,22]], 'H'=>[[1,44,16]]],
    3 => ['L'=>[[1,70,55]], 'M'=>[[1,70,44]], 'Q'=>[[2,35,17]], 'H'=>[[2,35,13]]],
    4 => ['L'=>[[1,100,80]], 'M'=>[[2,50,32]], 'Q'=>[[2,50,24]], 'H'=>[[4,25,9]]],
    5 => ['L'=>[[1,134,108]], 'M'=>[[2,67,43]], 'Q'=>[[2,33,15],[2,34,16]], 'H'=>[[2,33,11],[2,34,12]]],
    6 => ['L'=>[[2,86,68]], 'M'=>[[4,43,27]], 'Q'=>[[4,43,19]], 'H'=>[[4,43,15]]],
    7 => ['L'=>[[2,98,78]], 'M'=>[[4,49,31]], 'Q'=>[[2,32,14],[4,33,15]], 'H'=>[[4,39,13],[1,40,14]]],
    8 => ['L'=>[[2,121,97]], 'M'=>[[2,60,38],[2,61,39]], 'Q'=>[[4,40,18],[2,41,19]], 'H'=>[[4,40,14],[2,41,15]]],
    9 => ['L'=>[[2,146,116]], 'M'=>[[3,58,36],[2,59,37]], 'Q'=>[[4,36,16],[4,37,17]], 'H'=>[[4,36,12],[4,37,13]]],
    10 => ['L'=>[[2,86,68],[2,87,69]], 'M'=>[[4,69,43],[1,70,44]], 'Q'=>[[6,43,19],[2,44,20]], 'H'=>[[6,43,15],[2,44,16]]],
    11 => ['L'=>[[4,101,81]], 'M'=>[[1,80,50],[4,81,51]], 'Q'=>[[4,50,22],[4,51,23]], 'H'=>[[3,36,12],[8,37,13]]],
    12 => ['L'=>[[2,116,92],[2,117,93]], 'M'=>[[6,58,36],[2,59,37]], 'Q'=>[[4,46,20],[6,47,21]], 'H'=>[[7,42,14],[4,43,15]]],
    13 => ['L'=>[[4,133,107]], 'M'=>[[8,59,37],[1,60,38]], 'Q'=>[[8,44,20],[4,45,21]], 'H'=>[[12,33,11],[4,34,12]]],
    14 => ['L'=>[[3,145,115],[1,146,116]], 'M'=>[[4,64,40],[5,65,41]], 'Q'=>[[11,36,16],[5,37,17]], 'H'=>[[11,36,12],[5,37,13]]],
    15 => ['L'=>[[5,109,87],[1,110,88]], 'M'=>[[5,65,41],[5,66,42]], 'Q'=>[[5,54,24],[7,55,25]], 'H'=>[[11,36,12],[7,37,13]]],
    16 => ['L'=>[[5,122,98],[1,123,99]], 'M'=>[[7,73,45],[3,74,46]], 'Q'=>[[15,43,19],[2,44,20]], 'H'=>[[3,45,15],[13,46,16]]],
    17 => ['L'=>[[1,135,107],[5,136,108]], 'M'=>[[10,74,46],[1,75,47]], 'Q'=>[[1,50,22],[15,51,23]], 'H'=>[[2,42,14],[17,43,15]]],
    18 => ['L'=>[[5,150,120],[1,151,121]], 'M'=>[[9,69,43],[4,70,44]], 'Q'=>[[17,50,22],[1,51,23]], 'H'=>[[2,42,14],[19,43,15]]],
    19 => ['L'=>[[3,141,113],[4,142,114]], 'M'=>[[3,70,44],[11,71,45]], 'Q'=>[[17,47,21],[4,48,22]], 'H'=>[[9,39,13],[16,40,14]]],
    20 => ['L'=>[[3,135,107],[5,136,108]], 'M'=>[[3,67,41],[13,68,42]], 'Q'=>[[15,54,24],[5,55,25]], 'H'=>[[15,43,15],[10,44,16]]],
    21 => ['L'=>[[4,144,116],[4,145,117]], 'M'=>[[17,68,42]], 'Q'=>[[17,50,22],[6,51,23]], 'H'=>[[19,46,16],[6,47,17]]],
    22 => ['L'=>[[2,139,111],[7,140,112]], 'M'=>[[17,74,46]], 'Q'=>[[7,54,24],[16,55,25]], 'H'=>[[34,37,13]]],
    23 => ['L'=>[[4,151,121],[5,152,122]], 'M'=>[[4,75,47],[14,76,48]], 'Q'=>[[11,54,24],[14,55,25]], 'H'=>[[16,45,15],[14,46,16]]],
    24 => ['L'=>[[6,147,117],[4,148,118]], 'M'=>[[6,73,45],[14,74,46]], 'Q'=>[[11,54,24],[16,55,25]], 'H'=>[[30,46,16],[2,47,17]]],
    25 => ['L'=>[[8,132,106],[4,133,107]], 'M'=>[[8,75,47],[13,76,48]], 'Q'=>[[7,54,24],[22,55,25]], 'H'=>[[22,45,15],[13,46,16]]],
    26 => ['L'=>[[10,142,114],[2,143,115]], 'M'=>[[19,74,46],[4,75,47]], 'Q'=>[[28,50,22],[6,51,23]], 'H'=>[[33,46,16],[4,47,17]]],
    27 => ['L'=>[[8,152,122],[4,153,123]], 'M'=>[[22,73,45],[3,74,46]], 'Q'=>[[8,53,23],[26,54,24]], 'H'=>[[12,45,15],[28,46,16]]],
    28 => ['L'=>[[3,147,117],[10,148,118]], 'M'=>[[3,73,45],[23,74,46]], 'Q'=>[[4,54,24],[31,55,25]], 'H'=>[[11,45,15],[31,46,16]]],
    29 => ['L'=>[[7,146,116],[7,147,117]], 'M'=>[[21,73,45],[7,74,46]], 'Q'=>[[1,53,23],[37,54,24]], 'H'=>[[19,45,15],[26,46,16]]],
    30 => ['L'=>[[5,145,115],[10,146,116]], 'M'=>[[19,75,47],[10,76,48]], 'Q'=>[[15,54,24],[25,55,25]], 'H'=>[[23,45,15],[25,46,16]]],
    31 => ['L'=>[[13,145,115],[3,146,116]], 'M'=>[[2,74,46],[29,75,47]], 'Q'=>[[42,54,24],[1,55,25]], 'H'=>[[23,45,15],[28,46,16]]],
    32 => ['L'=>[[17,145,115]], 'M'=>[[10,74,46],[23,75,47]], 'Q'=>[[10,54,24],[35,55,25]], 'H'=>[[19,45,15],[35,46,16]]],
    33 => ['L'=>[[17,145,115],[1,146,116]], 'M'=>[[14,74,46],[21,75,47]], 'Q'=>[[29,54,24],[19,55,25]], 'H'=>[[11,45,15],[46,46,16]]],
    34 => ['L'=>[[13,145,115],[6,146,116]], 'M'=>[[14,74,46],[23,75,47]], 'Q'=>[[44,54,24],[7,55,25]], 'H'=>[[59,46,16],[1,47,17]]],
    35 => ['L'=>[[12,151,121],[7,152,122]], 'M'=>[[12,75,47],[26,76,48]], 'Q'=>[[39,54,24],[14,55,25]], 'H'=>[[22,45,15],[41,46,16]]],
    36 => ['L'=>[[6,151,121],[14,152,122]], 'M'=>[[6,75,47],[34,76,48]], 'Q'=>[[46,54,24],[10,55,25]], 'H'=>[[2,45,15],[64,46,16]]],
    37 => ['L'=>[[17,152,122],[4,153,123]], 'M'=>[[29,74,46],[14,75,47]], 'Q'=>[[49,54,24],[10,55,25]], 'H'=>[[24,45,15],[46,46,16]]],
    38 => ['L'=>[[4,152,122],[18,153,123]], 'M'=>[[13,74,46],[32,75,47]], 'Q'=>[[48,54,24],[14,55,25]], 'H'=>[[42,45,15],[32,46,16]]],
    39 => ['L'=>[[20,147,117],[4,148,118]], 'M'=>[[40,75,47],[7,76,48]], 'Q'=>[[43,54,24],[22,55,25]], 'H'=>[[10,45,15],[67,46,16]]],
    40 => ['L'=>[[19,148,118],[6,149,119]], 'M'=>[[18,75,47],[31,76,48]], 'Q'=>[[34,54,24],[34,55,25]], 'H'=>[[20,45,15],[61,46,16]]],
  ];
  const ALIGN_POS = [
    1 => [],
    2 => [6,18],
    3 => [6,22],
    4 => [6,26],
    5 => [6,30],
    6 => [6,34],
    7 => [6,22,38],
    8 => [6,24,42],
    9 => [6,26,46],
    10 => [6,28,50],
    11 => [6,30,54],
    12 => [6,32,58],
    13 => [6,34,62],
    14 => [6,26,46,66],
    15 => [6,26,48,70],
    16 => [6,26,50,74],
    17 => [6,30,54,78],
    18 => [6,30,56,82],
    19 => [6,30,58,86],
    20 => [6,34,62,90],
    21 => [6,28,50,72,94],
    22 => [6,26,50,74,98],
    23 => [6,30,54,78,102],
    24 => [6,28,54,80,106],
    25 => [6,32,58,84,110],
    26 => [6,30,58,86,114],
    27 => [6,34,62,90,118],
    28 => [6,26,50,74,98,122],
    29 => [6,30,54,78,102,126],
    30 => [6,26,52,78,104,130],
    31 => [6,30,56,82,108,134],
    32 => [6,34,60,86,112,138],
    33 => [6,30,58,86,114,142],
    34 => [6,34,62,90,118,146],
    35 => [6,30,54,78,102,126,150],
    36 => [6,24,50,76,102,128,154],
    37 => [6,28,54,80,106,132,158],
    38 => [6,32,58,84,110,136,162],
    39 => [6,26,54,82,110,138,166],
    40 => [6,30,58,86,114,142,170],
  ];

    // ---------------- Capacity & version selection --------------------------
    public static function dataCapacityBytes(int $version, string $level): int
    {
        $dataCW = 0;
        foreach (self::RS_BLOCKS[$version][$level] as [$num, $total, $data]) {
            $dataCW += $num * $data;
        }
        $countBits = $version <= 9 ? 8 : 16; // byte-mode char-count field width
        return intdiv($dataCW * 8 - 4 - $countBits, 8);
    }

    private static function chooseVersion(int $byteLen, string $level): int
    {
        for ($v = 1; $v <= 40; $v++) {
            if (self::dataCapacityBytes($v, $level) >= $byteLen) return $v;
        }
        throw new InvalidArgumentException(
            "Input too long: {$byteLen} bytes exceeds " .
            self::dataCapacityBytes(40, $level) . " byte max at level {$level}"
        );
    }

    // ---------------- Segment -> codewords -> RS blocks -> interleave ------
    private static function buildCodewords(array $bytes, int $version, string $level): array
    {
        $blockSpecs = self::RS_BLOCKS[$version][$level];
        $totalDataCW = 0;
        foreach ($blockSpecs as [$num, $total, $data]) $totalDataCW += $num * $data;

        // bit stream: mode indicator + char count + data
        $bits = [];
        $put = function (int $value, int $length) use (&$bits): void {
            for ($i = $length - 1; $i >= 0; $i--) $bits[] = ($value >> $i) & 1;
        };
        $put(0b0100, 4);                                    // byte mode
        $put(count($bytes), $version <= 9 ? 8 : 16);        // character count
        foreach ($bytes as $b) $put($b, 8);

        $capBits = $totalDataCW * 8;
        $put(0, min(4, $capBits - count($bits)));           // terminator
        while (count($bits) % 8 !== 0) $bits[] = 0;         // pad to byte boundary
        $pad = [0xEC, 0x11];                                // spec pad bytes
        $p = 0;
        while (count($bits) < $capBits) $put($pad[$p++ % 2], 8);

        // bits -> data codewords
        $dataCW = [];
        for ($i = 0, $n = count($bits); $i < $n; $i += 8) {
            $b = 0;
            for ($j = 0; $j < 8; $j++) $b = ($b << 1) | $bits[$i + $j];
            $dataCW[] = $b;
        }

        // split into blocks + EC per block
        $blocks = [];
        $ecBlocks = [];
        $ecPerBlock = 0;
        $off = 0;
        foreach ($blockSpecs as [$num, $total, $data]) {
            $ecPerBlock = $total - $data; // constant across groups per spec
            for ($i = 0; $i < $num; $i++) {
                $block = array_slice($dataCW, $off, $data);
                $off += $data;
                $blocks[] = $block;
                $ecBlocks[] = self::rsRemainder($block, $ecPerBlock);
            }
        }

        // interleave data codewords, then EC codewords
        $out = [];
        $maxData = 0;
        foreach ($blocks as $b) $maxData = max($maxData, count($b));
        for ($i = 0; $i < $maxData; $i++) {
            foreach ($blocks as $b) if ($i < count($b)) $out[] = $b[$i];
        }
        for ($i = 0; $i < $ecPerBlock; $i++) {
            foreach ($ecBlocks as $b) $out[] = $b[$i];
        }
        return $out;
    }

    // ---------------- Function patterns -------------------------------------
    /** @return array{0: array, 1: array, 2: int} [$m, $isFunc, $size] */
    private static function makeMatrix(int $version): array
    {
        $size = 17 + 4 * $version;
        $m = array_fill(0, $size, array_fill(0, $size, null));
        $isFunc = array_fill(0, $size, array_fill(0, $size, false));
        $set = function (int $r, int $c, bool $v) use (&$m, &$isFunc): void {
            $m[$r][$c] = $v;
            $isFunc[$r][$c] = true;
        };

        // finder patterns + light separators
        $finder = function (int $r0, int $c0) use (&$set, $size): void {
            for ($r = -1; $r <= 7; $r++) for ($c = -1; $c <= 7; $c++) {
                $rr = $r0 + $r; $cc = $c0 + $c;
                if ($rr < 0 || $rr >= $size || $cc < 0 || $cc >= $size) continue;
                $dark = ($r >= 0 && $r <= 6 && ($c === 0 || $c === 6))
                     || ($c >= 0 && $c <= 6 && ($r === 0 || $r === 6))
                     || ($r >= 2 && $r <= 4 && $c >= 2 && $c <= 4);
                $set($rr, $cc, $dark);
            }
        };
        $finder(0, 0);
        $finder(0, $size - 7);
        $finder($size - 7, 0);

        // timing patterns
        for ($i = 8; $i < $size - 8; $i++) {
            if (!$isFunc[6][$i]) $set(6, $i, $i % 2 === 0);
            if (!$isFunc[$i][6]) $set($i, 6, $i % 2 === 0);
        }

        // alignment patterns. skip only the three finder-corner combos.
        // Centers on the timing pattern are real and must be drawn.
        $pos = self::ALIGN_POS[$version];
        $last = count($pos) - 1;
        for ($i = 0; $i <= $last; $i++) for ($j = 0; $j <= $last; $j++) {
            if (($i === 0 && $j === 0) || ($i === 0 && $j === $last) || ($i === $last && $j === 0)) continue;
            $r = $pos[$i]; $c = $pos[$j];
            for ($dr = -2; $dr <= 2; $dr++) for ($dc = -2; $dc <= 2; $dc++) {
                $set($r + $dr, $c + $dc, max(abs($dr), abs($dc)) !== 1);
            }
        }

        // reserve format info areas (real values written after masking)
        for ($i = 0; $i < 9; $i++) {
            if (!$isFunc[8][$i]) $set(8, $i, false);
            if (!$isFunc[$i][8]) $set($i, 8, false);
        }
        for ($i = 0; $i < 8; $i++) {
            if (!$isFunc[8][$size - 1 - $i]) $set(8, $size - 1 - $i, false);
            if (!$isFunc[$size - 1 - $i][8]) $set($size - 1 - $i, 8, false);
        }
        $set($size - 8, 8, true); // the always-dark module

        // version info areas (v >= 7)
        if ($version >= 7) {
            for ($i = 0; $i < 18; $i++) {
                $set(intdiv($i, 3), $i % 3 + $size - 11, false);
                $set($i % 3 + $size - 11, intdiv($i, 3), false);
            }
        }
        return [$m, $isFunc, $size];
    }

    // ---------------- BCH codes for format / version info  (see: Bose-Chaudhuri-Hocquenghem) -------------------
    private static function bchDigit(int $n): int
    {
        $d = 0;
        while ($n !== 0) { $d++; $n >>= 1; }
        return $d;
    }

    private static function bchRemainder(int $data, int $gen): int
    {
        $d = $data;
        while (self::bchDigit($d) >= self::bchDigit($gen)) {
            $d ^= $gen << (self::bchDigit($d) - self::bchDigit($gen));
        }
        return $d;
    }

    private const G15 = 0b10100110111;             // format generator, BCH(15,5)
    private const G18 = 0b1111100100101;           // version generator, BCH(18,6)
    private const FORMAT_MASK = 0b101010000010010; // never-all-zero guarantee
    private const LEVEL_BITS = ['L' => 1, 'M' => 0, 'Q' => 3, 'H' => 2];

    private static function formatBits(string $level, int $maskId): int
    {
        $data = (self::LEVEL_BITS[$level] << 3) | $maskId;
        return (($data << 10) | self::bchRemainder($data << 10, self::G15)) ^ self::FORMAT_MASK;
    }

    private static function versionBits(int $version): int
    {
        return ($version << 12) | self::bchRemainder($version << 12, self::G18);
    }

    private static function placeFormat(array &$m, int $size, int $bits): void
    {
        for ($i = 0; $i < 15; $i++) {
            $mod = (($bits >> $i) & 1) === 1;
            // copy 1: around the top-left finder
            if ($i < 6)      $m[$i][8] = $mod;
            elseif ($i < 8)  $m[$i + 1][8] = $mod;       // hop the timing row
            else             $m[$size - 15 + $i][8] = $mod;
            // copy 2: split under top-right / beside bottom-left finders
            if ($i < 8)      $m[8][$size - $i - 1] = $mod;
            elseif ($i < 9)  $m[8][15 - $i] = $mod;      // hop the timing column
            else             $m[8][15 - $i - 1] = $mod;
        }
    }

    private static function placeVersion(array &$m, int $size, int $bits): void
    {
        for ($i = 0; $i < 18; $i++) {
            $mod = (($bits >> $i) & 1) === 1;
            $m[intdiv($i, 3)][$i % 3 + $size - 11] = $mod;
            $m[$i % 3 + $size - 11][intdiv($i, 3)] = $mod;
        }
    }

    // ---------------- Zigzag data placement + the 8 mask formulas ----------
    private static function maskAt(int $id, int $r, int $c): bool
    {
        return match ($id) {
            0 => ($r + $c) % 2 === 0,
            1 => $r % 2 === 0,
            2 => $c % 3 === 0,
            3 => ($r + $c) % 3 === 0,
            4 => (intdiv($r, 2) + intdiv($c, 3)) % 2 === 0,
            5 => (($r * $c) % 2) + (($r * $c) % 3) === 0,
            6 => ((($r * $c) % 2) + (($r * $c) % 3)) % 2 === 0,
            7 => ((($r + $c) % 2) + (($r * $c) % 3)) % 2 === 0,
        };
    }

    private static function placeData(array &$m, array $isFunc, int $size, array $cw, int $maskId): void
    {
        $byteIndex = 0;
        $bitIndex = 7;
        $row = $size - 1;
        $inc = -1;
        $total = count($cw);
        // two-module-wide columns, right to left, snaking; timing column 6 skipped
        for ($col = $size - 1; $col > 0; $col -= 2) {
            if ($col === 6) $col--;
            while (true) {
                for ($c = 0; $c < 2; $c++) {
                    $cc = $col - $c;
                    if (!$isFunc[$row][$cc]) {
                        $dark = false;
                        if ($byteIndex < $total) {
                            $dark = (($cw[$byteIndex] >> $bitIndex) & 1) === 1;
                        }
                        if (self::maskAt($maskId, $row, $cc)) $dark = !$dark;
                        $m[$row][$cc] = $dark;
                        if (--$bitIndex === -1) { $byteIndex++; $bitIndex = 7; }
                    }
                }
                $row += $inc;
                if ($row < 0 || $row >= $size) { $row -= $inc; $inc = -$inc; break; }
            }
        }
    }

    // ---------------- Penalty scoring (ISO rules N1–N4) ---------------------
    private static function penalty(array $m, int $size): int
    {
        $score = 0;
        // N1: runs of >=5 same-colored modules, rows and columns
        for ($dir = 0; $dir < 2; $dir++) {
            for ($i = 0; $i < $size; $i++) {
                $run = 1;
                for ($j = 1; $j < $size; $j++) {
                    $cur  = $dir ? $m[$j][$i]     : $m[$i][$j];
                    $prev = $dir ? $m[$j - 1][$i] : $m[$i][$j - 1];
                    if ($cur === $prev) {
                        $run++;
                        if ($j === $size - 1 && $run >= 5) $score += 3 + ($run - 5);
                    } else {
                        if ($run >= 5) $score += 3 + ($run - 5);
                        $run = 1;
                    }
                }
            }
        }
        // N2: 2x2 same-color blocks
        for ($r = 0; $r < $size - 1; $r++) for ($c = 0; $c < $size - 1; $c++) {
            if ($m[$r][$c] === $m[$r][$c + 1]
                && $m[$r][$c] === $m[$r + 1][$c]
                && $m[$r][$c] === $m[$r + 1][$c + 1]) $score += 3;
        }
        // N3: 1011101 finder-lookalike flanked by 0000
        $pat1 = [true,false,true,true,true,false,true,false,false,false,false];
        $pat2 = [false,false,false,false,true,false,true,true,true,false,true];
        for ($dir = 0; $dir < 2; $dir++) {
            for ($i = 0; $i < $size; $i++) {
                for ($j = 0; $j <= $size - 11; $j++) {
                    $ok1 = true; $ok2 = true;
                    for ($k = 0; $k < 11; $k++) {
                        $v = $dir ? $m[$j + $k][$i] : $m[$i][$j + $k];
                        if ($v !== $pat1[$k]) $ok1 = false;
                        if ($v !== $pat2[$k]) $ok2 = false;
                        if (!$ok1 && !$ok2) break;
                    }
                    if ($ok1) $score += 40;
                    if ($ok2) $score += 40;
                }
            }
        }
        // N4: dark proportion, 10 points per 5% away from 50%
        $dark = 0;
        for ($r = 0; $r < $size; $r++) for ($c = 0; $c < $size; $c++) if ($m[$r][$c]) $dark++;
        $score += intdiv((int) abs($dark * 100 / ($size * $size) - 50), 5) * 10;
        return $score;
    }

    // ---------------- Public ------------------
    /**
     * @param string $text  Any string (raw bytes are encoded; UTF-8 works fine)
     * @param string $level 'L' | 'M' | 'Q' | 'H'
     * @return array{modules: bool[][], size: int, version: int, mask: int, level: string}
     */
    public static function encode(string $text, string $level = 'M'): array
    {
        if (!isset(self::LEVEL_BITS[$level])) {
            throw new InvalidArgumentException("EC level must be one of L, M, Q, H");
        }
        self::initGF();
        $bytes = array_values(unpack('C*', $text) ?: []);
        $version = self::chooseVersion(count($bytes), $level);
        $codewords = self::buildCodewords($bytes, $version, $level);

        $best = null;
        $bestScore = PHP_INT_MAX;
        $bestMask = -1;
        for ($maskId = 0; $maskId < 8; $maskId++) {
            [$m, $isFunc, $size] = self::makeMatrix($version);
            self::placeData($m, $isFunc, $size, $codewords, $maskId);
            self::placeFormat($m, $size, self::formatBits($level, $maskId));
            if ($version >= 7) self::placeVersion($m, $size, self::versionBits($version));
            $score = self::penalty($m, $size);
            if ($score < $bestScore) {
                $bestScore = $score;
                $best = [$m, $size];
                $bestMask = $maskId;
            }
        }
        return [
            'modules' => $best[0],
            'size'    => $best[1],
            'version' => $version,
            'mask'    => $bestMask,
            'level'   => $level,
        ];
    }

    // ---------------- PNG writer (pure PHP: pack + crc32 + gzcompress) ------
    /**
     * Render as an 8-bit grayscale PNG. $minPixels controls resolution: the
     * module scale is chosen so the image is at least this many pixels wide.
     */
    public static function toPng(array $qr, int $minPixels = 1200, int $quietZone = 4): string
    {
        $size = $qr['size'];
        $scale = max(4, (int) ceil($minPixels / ($size + $quietZone * 2)));
        $px = ($size + $quietZone * 2) * $scale;

        // build one scanline per module row, then repeat it $scale times
        $raw = '';
        $blankLine = "\x00" . str_repeat("\xff", $px); // filter byte 0 + white pixels
        for ($i = 0; $i < $quietZone * $scale; $i++) $raw .= $blankLine;
        for ($r = 0; $r < $size; $r++) {
            $line = "\x00" . str_repeat("\xff", $quietZone * $scale);
            for ($c = 0; $c < $size; $c++) {
                $line .= str_repeat($qr['modules'][$r][$c] ? "\x00" : "\xff", $scale);
            }
            $line .= str_repeat("\xff", $quietZone * $scale);
            $raw .= str_repeat($line, $scale);
        }
        for ($i = 0; $i < $quietZone * $scale; $i++) $raw .= $blankLine;

        $chunk = function (string $type, string $data): string {
            return pack('N', strlen($data)) . $type . $data . pack('N', crc32($type . $data));
        };
        // IHDR: width, height, bit depth 8, color type 0 (grayscale), no interlace
        $ihdr = pack('NN', $px, $px) . "\x08\x00\x00\x00\x00";
        return "\x89PNG\r\n\x1a\n"
            . $chunk('IHDR', $ihdr)
            . $chunk('IDAT', gzcompress($raw, 9))
            . $chunk('IEND', '');
    }

    // ---------------- "mom can we buy SVG writer?"----"we have SVG writer at home, honey"---------------
    public static function toSvg(array $qr, int $quietZone = 4): string
    {
        $size = $qr['size'];
        $dim = $size + $quietZone * 2;
        $rects = '';
        for ($r = 0; $r < $size; $r++) {
            for ($c = 0; $c < $size; $c++) {
                if (!$qr['modules'][$r][$c]) continue;
                // merge horizontal runs into single rects to keep the file small
                $run = 1;
                while ($c + $run < $size && $qr['modules'][$r][$c + $run]) $run++;
                $x = $c + $quietZone;
                $y = $r + $quietZone;
                $rects .= "<rect x=\"{$x}\" y=\"{$y}\" width=\"{$run}\" height=\"1\"/>";
                $c += $run - 1;
            }
        }
        return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' . $dim . ' ' . $dim . '"'
            . ' shape-rendering="crispEdges">'
            . '<rect width="' . $dim . '" height="' . $dim . '" fill="#fff"/>'
            . '<g fill="#000">' . $rects . '</g></svg>';
    }

    // ---------------- Data URIs: embed directly in an <img src> -------------
    /** e.g. <img src="<?= QR::pngDataUri($qr) ?>" width="300" alt="QR code"> */
    public static function pngDataUri(array $qr, int $minPixels = 1200): string
    {
        return 'data:image/png;base64,' . base64_encode(self::toPng($qr, $minPixels));
    }

    public static function svgDataUri(array $qr): string
    {
        return 'data:image/svg+xml;base64,' . base64_encode(self::toSvg($qr));
    }
}
