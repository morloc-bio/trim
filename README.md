# trim

Trim Galore style adapter detection and quality and adapter trimming of sequencing reads

## Installation

Install Morloc, build an environment if you do not have one, then enter a
shell in it and install this module and its Rust implementation:

```sh
curl -fsSL https://morloc.io/install.sh | sh
mim new      # build the environment
mim shell    # enter the environment
morloc install morloc-bio/trim
morloc install morloc-bio/trim-rust
morloc install morloc-bio/convert-rust
```

Details on Morloc and its installation are in the
[documentation](https://morloc-project.github.io/docs/).

## Examples

Import trim with its implementation, read FASTQ with convert, and build a tool from it:

```sh
cat > tools.loc << 'EOF'
module tools (adapters, trimSe, trimPe, stats, trimAuto)

import root
import bio/bio
import bio/convert
import bio/trim
import bio/trim-rust
import bio/convert-rust

--' Count the known adapters in a FASTQ file
adapters :: Str -> <IO> AdapterCounts
adapters fq = do
  rs <- collectSource (readFastq fq)
  adapterCountsReads rs

--' Trim single-end reads with Trim Galore's defaults
trimSe :: Str -> Str -> <IO> ()
trimSe fq out = do
  rs <- collectSource (readFastq fq)
  writeFastq out (listSource (.reads (trimReads defaultTrimOpts rs)))

--' Trim read pairs, keeping mates of at least a given length
trimPe :: Int -> Str -> Str -> Str -> Str -> <IO> ()
trimPe n r1 r2 o1 o2 = do
  ps <- collectSource (readFastqPairs r1 r2)
  writeFastqPairs o1 o2 (listSource (.pairs (trimPairs (.(.minLength = n) defaultTrimOpts) ps)))

--' What trimming read pairs does
stats :: Str -> Str -> <IO> TrimStats
stats r1 r2 = do
  ps <- collectSource (readFastqPairs r1 r2)
  trimStats defaultTrimOpts ps

--' Trim single-end reads with the adapter they hold
trimAuto :: Str -> Str -> <IO> ()
trimAuto fq out = do
  rs <- collectSource (readFastq fq)
  let o = withDetectedAdapter (adapterCountsReads rs) defaultTrimOpts
  writeFastq out (listSource (.reads (trimReads o rs)))
EOF
morloc make -o tools tools.loc

# r1 ends in the Illumina adapter, r2 in low-quality bases, r3 is short
printf '@%s\n%s\n+\n%s\n' \
  r1 ACGTTGCAAGCTTGACCTAGGCATCAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII \
  r2 CCATGGTTCAGCTTGACGTAGCTTGACTGG IIIIIIIIIIIIIIIIIIIIIIIII##### \
  r3 TTGCACCGTAAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIII > reads.fq
printf '@%s\n%s\n+\n%s\n' \
  p1 ACGTTGCAAGCTTGACCTAGGCATCAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII \
  p2 TTGCACCGTAAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIII > r_1.fq
printf '@%s\n%s\n+\n%s\n' \
  p1 GATGCCTAGGTCAAGCTTGCAACGTAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII \
  p2 TACGGTGCAAAGATCGGAAGAGC IIIIIIIIIIIIIIIIIIIIIII > r_2.fq
printf '@n1\nACGTTGCAAGCTTGACCTAGGCATCCTGTCTCTTATA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' > nextera.fq
```

Count the reads holding each known adapter:

```sh
./tools adapters reads.fq
{"illumina":2,"nextera":0,"smallRna":0,"reads":3}
```

Trim reads with the defaults, dropping those left shorter than 20 bases:

```sh
./tools trimSe reads.fq out.fq && cat out.fq
@r1
ACGTTGCAAGCTTGACCTAGGCATC
+
IIIIIIIIIIIIIIIIIIIIIIIII
@r2
CCATGGTTCAGCTTGACGTAGCTTG
+
IIIIIIIIIIIIIIIIIIIIIIIII
```

Trim read pairs, keeping pairs whose mates both keep at least 10 bases:

```sh
./tools trimPe 10 r_1.fq r_2.fq o_1.fq o_2.fq && paste o_1.fq o_2.fq
@p1	@p1
ACGTTGCAAGCTTGACCTAGGCATC	GATGCCTAGGTCAAGCTTGCAACGT
+	+
IIIIIIIIIIIIIIIIIIIIIIIII	IIIIIIIIIIIIIIIIIIIIIIIII
@p2	@p2
TTGCACCGTA	TACGGTGCAA
+	+
IIIIIIIIII	IIIIIIIIII
```

Report what trimming read pairs with the defaults does:

```sh
./tools stats r_1.fq r_2.fq
{"pairs":2,"kept":1,"basesIn":[61,61],"qualityBases":[0,0],"adapterBases":[26,26],"basesOut":[25,25],"adapterReads":[2,2],"adapterLengths":[[0,0,0,0,0,0,0,0,0,0,0,0,0,2],[0,0,0,0,0,0,0,0,0,0,0,0,0,2]],"lengths":[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2]}
```

Detect the Nextera adapter in the reads and trim it:

```sh
./tools trimAuto nextera.fq n.fq && cat n.fq
@n1
ACGTTGCAAGCTTGACCTAGGCATC
+
IIIIIIIIIIIIIIIIIIIIIIIII
```
