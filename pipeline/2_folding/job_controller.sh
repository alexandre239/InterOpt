#!/usr/bin/env bash

QOSMaxSubmitJobPerUserLimit=366
SAFE_DIF=10
SLEEP_MIN=0
SLEEP_MAX=1

rand_sleep() {
  awk -v seed="$(od -An -N4 -tu4 /dev/urandom)" -v a="$SLEEP_MIN" -v b="$SLEEP_MAX" \
      'BEGIN { srand(seed); print a + rand() * (b - a) }'
}

with_capacity_and_submit() {
  local input_num_jobs=$1; shift

  while :; do

    # 1) Check how many jobs you (the user) currently have submitted (R + PD)
    local current
    current=$(squeue -h -u "$USER" -r | wc -l || echo 999999)

    # 2) If within headroom, try to submit
    if (( current + input_num_jobs <= QOSMaxSubmitJobPerUserLimit - SAFE_DIF )); then
      # Submit and classify errors
      local out rc err_file err
      err_file="$(mktemp)"
      out="$("$@" 2>"$err_file")"; rc=$?
      if (( rc == 0 )); then
        printf '%s\n' "$out"
        rm -f "$err_file"
        return 0
      fi

      err="$(cat "$err_file")"; rm -f "$err_file"

      # Retry only on submit-limit/QOS-limit errors
      if grep -qiE 'QOSMaxSubmitJobPerUserLimit|submit limit|job submission limit|QOS.*limit' <<<"$err"; then
        >&2 echo "[manager] sbatch hit submit/QOS limit; backing off and retrying..."
        sleep "$(rand_sleep)"
        continue
      else
        >&2 echo "[manager] sbatch failed (rc=$rc): $err"
        return "$rc"
      fi
    fi

    # 3) Not enough headroom yet → wait with jitter and re-check
    >&2 echo "[manager] Have $current jobs queued; waiting to add $input_num_jobs..."
    sleep "$(rand_sleep)"
  done
}