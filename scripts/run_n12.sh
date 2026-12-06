#!/bin/sh
# Driver for n = 12: MOD shards, P parallel workers, restartable (finished shards are skipped).
N=12; MOD=${MOD:-256}; P=${P:-2}; OUT=${OUT:-n12}
mkdir -p $OUT
seq 0 $((MOD-1)) | xargs -P $P -I{} sh -c \
  "[ -f $OUT/shard\$(printf %05d {}).done ] || python3 twograph_deck_search.py stage1 $N {} $MOD $OUT >> $OUT/stage1.log 2>&1"
python3 twograph_deck_search.py stage2 $N $MOD $OUT > $OUT/summary.txt 2>&1
