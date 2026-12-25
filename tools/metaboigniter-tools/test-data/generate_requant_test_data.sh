#!/bin/bash
# Writes the requant_* fixtures: the nf-core/metaboigniter 2.1.0 requantification
# chain (FeatureFinderMetabo, FeatureLinkerUnlabeledKD, lib_generator.py,
# FeatureFinderMetaboIdent, requantification_qc.py, gapfill_consensus.py) with the
# pipeline defaults, run on the synthetic runs of generate_test_data.py --requant.
# OpenMS assigns random unique IDs, so a rerun gives new IDs (the tests compare the
# tool outputs with files written from the same inputs, so they stay valid).
#
# Usage: generate_requant_test_data.sh <empty work dir>   (needs docker)
set -euo pipefail
W=$(cd "$1" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=$(cd "$HERE/../bin" && pwd)
PYIMG=quay.io/biocontainers/pyopenms:3.6.0--py311hbf5b9ba_0
OMS=quay.io/biocontainers/openms:3.6.0--hc52dbad_0
d() { docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$W:/w" -v "$BIN:/scripts:ro" -v "$HERE:/td:ro" -w /w "$@"; }

d $PYIMG python -I /td/generate_test_data.py --requant /w
for s in S1 S2 S3; do
  d $OMS FeatureFinderMetabo -in $s.mzML -out $s.featureXML \
    -algorithm:common:noise_threshold_int 10 -algorithm:common:chrom_peak_snr 3 -algorithm:common:chrom_fwhm 5 \
    -algorithm:ffm:charge_lower_bound 1 -algorithm:ffm:charge_upper_bound 1 -algorithm:epd:min_fwhm 1 -algorithm:epd:max_fwhm 60 \
    -algorithm:ffm:local_rt_range 10 -algorithm:ffm:local_mz_range 6.5 -no_progress
done
d $OMS FeatureLinkerUnlabeledKD -in S1.featureXML S2.featureXML S3.featureXML -out linked.consensusXML \
  -algorithm:link:rt_tol 30 -algorithm:link:mz_tol 10 -no_progress
for s in S1 S2 S3; do
  d $PYIMG python -I /scripts/lib_generator.py --consensus linked.consensusXML --features $s.featureXML --sample $s \
    --polarity positive --rt-margin 30 --library $s.library.tsv --targets $s.targets.tsv --originals $s.originals.tsv --sample-map $s.sample_map.tsv
done
# only S3 has targets
d $OMS FeatureFinderMetaboIdent -id S3.library.tsv -in S3.mzML -out S3.ffmi.featureXML \
  -extract:mz_window 10 -extract:n_isotopes 2 -detect:peak_width 60 -detect:min_peak_width 0.2 -detect:signal_to_noise 0.8 \
  -model:type symmetric -model:add_zeros 0.2 -model:no_imputation -model:check:min_area 1 -model:check:boundaries 0.5 \
  -model:check:width 10 -model:check:asymmetry 10 -EMGScoring:max_iteration 100 -EMGScoring:init_mom false -no_progress
for s in S1 S2; do
  d $PYIMG python -I /scripts/requantification_qc.py --sample $s --targets $s.targets.tsv --originals $s.originals.tsv \
    --mz-window 10 --min-apex-signal-fraction 0.3 --output-candidates $s.candidates.tsv --output-fills $s.fills.tsv
done
d $PYIMG python -I /scripts/requantification_qc.py --sample S3 --targets S3.targets.tsv --originals S3.originals.tsv \
  --candidates S3.ffmi.featureXML --mz-window 10 --min-apex-signal-fraction 0.3 \
  --output-candidates S3.candidates.tsv --output-fills S3.fills.tsv
d $PYIMG python -I /scripts/gapfill_consensus.py --consensus linked.consensusXML \
  --sample-tables S1 S1.sample_map.tsv S1.candidates.tsv S1.fills.tsv \
  --sample-tables S2 S2.sample_map.tsv S2.candidates.tsv S2.fills.tsv \
  --sample-tables S3 S3.sample_map.tsv S3.candidates.tsv S3.fills.tsv \
  --output-consensus gapfilled.consensusXML --mask mask.tsv --provenance provenance.tsv --summary summary.tsv

cd "$W"
cp linked.consensusXML requant_linked.consensusXML
cp S3.ffmi.featureXML requant_S3.ffmi.featureXML
for s in S1 S2 S3; do
  cp $s.featureXML requant_$s.featureXML
  for t in library targets originals sample_map candidates fills; do cp $s.$t.tsv requant_$s.$t.tsv; done
done
for f in gapfilled.consensusXML mask.tsv provenance.tsv summary.tsv; do cp $f requant_$f; done
# not used by any test
rm requant_S2.featureXML requant_S2.library.tsv requant_S2.targets.tsv
echo "requant_* fixtures written to $W"
