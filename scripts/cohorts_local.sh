#!/usr/bin/env bash
# Generate the pattern cohorts (UIP, fibrotic NSIP) and the Mexico City altitude cohorts on the cores of
# one machine, without a scheduler. Run from the root of the repository.
#
#   bash scripts/cohorts_local.sh                       # everything, on every core it can see
#   JOBS=96 bash scripts/cohorts_local.sh               # leave some cores free
#   WHAT=patterns bash scripts/cohorts_local.sh         # only big2_uip and big2_nsip
#   WHAT=altitude bash scripts/cohorts_local.sh         # only big2_cdmx, adv2_cdmx and altF_cdmx
#   WHAT=advanced bash scripts/cohorts_local.sh         # only adv2_uip and adv2_nsip (advanced disease by pattern)
#   WHAT=location bash scripts/cohorts_local.sh         # where the lesion sits: scar only, field, half field (big2 and adv2)
#   WHAT=3d bash scripts/cohorts_local.sh               # the manuscript and lesion-location cohorts in the 3D lung
#   WHAT=rv bash scripts/cohorts_local.sh               # the manuscript and pattern cohorts with the ventricle calibrated to patients (EDV_max 152 mL)
#   WHAT=mechanism bash scripts/cohorts_local.sh        # altF and altF_cdmx: lesion proportional to the extent of fibrosis
#   LIMIT=60 WHAT=scar bash scripts/cohorts_local.sh    # scar-only lesion 5.8 times more severe; the article uses the first 60 cases (data/scar_severity.tsv)
#   WHAT=ageing bash scripts/cohorts_local.sh           # the calibrated cohort without vascular ageing and with 0.5 and 1.5 times the offset (data/ageing_sensitivity.tsv)
#   WHAT=paired bash scripts/cohorts_local.sh           # the calibrated cohort without any lesion: same fibrosis, for paired comparisons
#   WHAT=population bash scripts/cohorts_local.sh       # cohorts of the article with the left atrial pressure of each case (results/population), then their tables and an archive
#   WHAT=severe bash scripts/cohorts_local.sh           # severe lesions only, by pattern: reference visits of 45 to 65 mmHg for the individual estimate
#   WHAT=sensitivity bash scripts/cohorts_local.sh      # tau1.0, tau3.0, pv0.50, pv0.85, then table S17 and figure S2
#   WHAT=flow bash scripts/cohorts_local.sh             # pressure-flow response of 70 cases, then table S16 and Figure 6
#   WHAT=tree bash scripts/cohorts_local.sh             # 12 cases with 1,024 units (several minutes each), then table S6
#   WHAT=paper bash scripts/cohorts_local.sh            # sensitivity, flow and tree: what the manuscript needs beyond the shipped cohorts
#   PB=585 WHAT=patterns bash scripts/cohorts_local.sh  # pattern cohorts at Mexico City altitude
#   LIMIT=4 bash scripts/cohorts_local.sh               # pilot: the first 4 cases of each cohort
#   nohup bash scripts/cohorts_local.sh > logs/cohorts.log 2>&1 &     # detached; follow with tail -f
#
# Same seeds as the manuscript cohorts, so a difference between cohorts comes from the pattern or the
# altitude and not from a different draw of cases. One case takes 25 to 60 s of one core: the 760 cases
# are about 8 core-hours, some 6 min on 96 cores. Every case is written atomically and finished cases
# are skipped, so the run is resumable: run the script again.
set -euo pipefail

JOBS=${JOBS:-$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 4 )}
WHAT=${WHAT:-all}
PB=${PB:-760}                                 # barometric pressure of the pattern cohorts
PY=${PY:-python3}
LIMIT=${LIMIT:-0}                             # >0: only the first LIMIT cases of each cohort (pilot)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
DIR=results/ph_cohorts
if [ "$WHAT" = population ]; then DIR=results/population; fi
export LUPNET_COHORTS="$PWD/$DIR"
mkdir -p logs "$DIR"

BIG="--n 200 --seed 5000 --pseed 20000 --lo 0.25 --hi 0.85"
ADV="--n 60 --seed 6000 --pseed 30000 --lo 0.12 --hi 0.45"
ALT="--n 100 --seed 7000 --pseed 40000 --vmode fibrosis"
SUF=""; [ "$PB" != "760" ] && SUF="_pb$PB"
# tag<TAB>cases<TAB>arguments
SPECS=""
if [ "$WHAT" = all ] || [ "$WHAT" = patterns ]; then
    SPECS+="big2_uip$SUF"$'\t'"200"$'\t'"$BIG --pattern uip --PB $PB"$'\n'
    SPECS+="big2_nsip$SUF"$'\t'"200"$'\t'"$BIG --pattern nsip --PB $PB"$'\n'
fi
if [ "$WHAT" = all ] || [ "$WHAT" = altitude ]; then
    SPECS+="big2_cdmx"$'\t'"200"$'\t'"$BIG --PB 585"$'\n'
    SPECS+="adv2_cdmx"$'\t'"60"$'\t'"$ADV --PB 585"$'\n'
    SPECS+="altF_cdmx"$'\t'"100"$'\t'"$ALT --PB 585"$'\n'
fi
if [ "$WHAT" = all ] || [ "$WHAT" = advanced ]; then
    SPECS+="adv2_uip$SUF"$'\t'"60"$'\t'"$ADV --pattern uip --PB $PB"$'\n'
    SPECS+="adv2_nsip$SUF"$'\t'"60"$'\t'"$ADV --pattern nsip --PB $PB"$'\n'
fi
if [ "$WHAT" = location ]; then
    # same lesion draws as big2 / adv2; a_scale gives each mechanism the PH prevalence of the diffuse cohort in
    # mild-to-moderate disease (THEORY.md, section 5.1). Half field: diffuse A/2 plus field 3 x A/2.
    SPECS+="big2_scar"$'\t'"200"$'\t'"$BIG --where scar"$'\n'
    SPECS+="big2_field"$'\t'"200"$'\t'"$BIG --where field --a_scale 5.8"$'\n'
    SPECS+="big2_mix50"$'\t'"200"$'\t'"$BIG --where mixed --mix 0.25 --a_scale 2.0"$'\n'
    SPECS+="adv2_field"$'\t'"60"$'\t'"$ADV --where field --a_scale 5.8"$'\n'
    SPECS+="adv2_mix50"$'\t'"60"$'\t'"$ADV --where mixed --mix 0.25 --a_scale 2.0"$'\n'
fi
if [ "$WHAT" = 3d ]; then
    # the same draws in the 3D lung (units in a lung-shaped volume, asymmetric tree, 3D neighbours)
    SPECS+="big2_vol"$'\t'"200"$'\t'"$BIG --geometry anatomical"$'\n'
    SPECS+="adv2_vol"$'\t'"60"$'\t'"$ADV --geometry anatomical"$'\n'
    SPECS+="big2_scar_vol"$'\t'"200"$'\t'"$BIG --geometry anatomical --where scar"$'\n'
    SPECS+="big2_field_vol"$'\t'"200"$'\t'"$BIG --geometry anatomical --where field --a_scale 5.8"$'\n'
    SPECS+="adv2_field_vol"$'\t'"60"$'\t'"$ADV --geometry anatomical --where field --a_scale 5.8"$'\n'
    SPECS+="big2_mix50_vol"$'\t'"200"$'\t'"$BIG --geometry anatomical --where mixed --mix 0.25 --a_scale 2.0"$'\n'
    SPECS+="adv2_mix50_vol"$'\t'"60"$'\t'"$ADV --geometry anatomical --where mixed --mix 0.25 --a_scale 2.0"$'\n'
fi
if [ "$WHAT" = rv ]; then                     # right-ventricular output falls above an mPAP of 40 mmHg (59 in the manuscript cohorts)
    SPECS+="big2_rv"$'\t'"200"$'\t'"$BIG --edv_max 152"$'\n'
    SPECS+="adv2_rv"$'\t'"60"$'\t'"$ADV --edv_max 152"$'\n'
    SPECS+="big2_uip_rv"$'\t'"200"$'\t'"$BIG --pattern uip --edv_max 152"$'\n'
    SPECS+="adv2_uip_rv"$'\t'"60"$'\t'"$ADV --pattern uip --edv_max 152"$'\n'
    SPECS+="big2_nsip_rv"$'\t'"200"$'\t'"$BIG --pattern nsip --edv_max 152"$'\n'
    SPECS+="adv2_nsip_rv"$'\t'"60"$'\t'"$ADV --pattern nsip --edv_max 152"$'\n'
fi
if [ "$WHAT" = mechanism ]; then
    SPECS+="altF"$'\t'"100"$'\t'"$ALT"$'\n'
    SPECS+="altF_cdmx"$'\t'"100"$'\t'"$ALT --PB 585"$'\n'
fi
if [ "$WHAT" = paired ]; then                 # same seeds as big2, so every case has the fibrosis of its pair
    SPECS+="big2_nolesion"$'\t'"200"$'\t'"$BIG --p_vasc 0"$'\n'
fi
if [ "$WHAT" = ageing ]; then                 # vascular ageing off (with and without the lesion) and at half and 1.5 times its offset
    SPECS+="big2_age0"$'\t'"200"$'\t'"$BIG --p_vasc 0 --age_M 0 --age_sigma 0"$'\n'
    SPECS+="big2_age0_lesion"$'\t'"200"$'\t'"$BIG --age_M 0 --age_sigma 0"$'\n'
    SPECS+="big2_age15"$'\t'"60"$'\t'"$BIG --p_vasc 0 --age_M 0.15"$'\n'
    SPECS+="big2_age45"$'\t'"60"$'\t'"$BIG --p_vasc 0 --age_M 0.45"$'\n'
fi
if [ "$WHAT" = scar ]; then                   # scar-only lesion with the severity factor of the spreading lesion
    SPECS+="big2_scar_x5.8"$'\t'"200"$'\t'"$BIG --where scar --a_scale 5.8"$'\n'
fi
if [ "$WHAT" = severe ]; then                 # every case has a lesion, median severity 15 (1.5 in the manuscript cohorts); ventricle as in WHAT=rv
    SEV="--n 120 --seed 8000 --pseed 50000 --lo 0.15 --hi 0.85 --p_vasc 1.0 --a_med 15 --a_sig 0.6 --edv_max 152"
    SPECS+="sev2"$'\t'"120"$'\t'"$SEV"$'\n'
    SPECS+="sev2_uip"$'\t'"120"$'\t'"$SEV --pattern uip"$'\n'
    SPECS+="sev2_nsip"$'\t'"120"$'\t'"$SEV --pattern nsip"$'\n'
fi
if [ "$WHAT" = sensitivity ] || [ "$WHAT" = paper ]; then
    SPECS+="tau1.0"$'\t'"200"$'\t'"$BIG --tau 1.0"$'\n'
    SPECS+="tau3.0"$'\t'"200"$'\t'"$BIG --tau 3.0"$'\n'
    SPECS+="pv0.50"$'\t'"200"$'\t'"$BIG --p_vasc 0.50"$'\n'
    SPECS+="pv0.85"$'\t'"200"$'\t'"$BIG --p_vasc 0.85"$'\n'
fi
if [ "$WHAT" = population ]; then
    # A design that covers every plausible lesion: the published cohorts and the calibration enter afterwards as weights
    # (src/population.py), so a change of calibration does not need new runs. Healthy lung calibrated at 8 mmHg of left
    # atrial pressure and at the resistance of healthy adults of 51 to 69 years, hence no further ageing of the vessels.
    NP=${NP:-600}; COMMON="--lap_cal 8 --kappa 0.1"; YOUNG="--age_M 0 --age_sigma 0"; LAPS="--lap_mean 8.4 --lap_sd 4.2"
    POP="--n $NP --seed 9000 --pseed 60000 --lo 0.12 --hi 0.92 $COMMON"; LES="--p_vasc 0.85 --a_med 1.0 --a_sig 1.5"
    SPECS+="pop_none"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG --p_vasc 0"$'\n'
    SPECS+="pop_scar"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES --where scar"$'\n'
    SPECS+="pop_field"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES --where field --a_scale 5.8"$'\n'
    SPECS+="pop_mixed"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES --where mixed --mix 0.25 --a_scale 2.0"$'\n'
    SPECS+="pop_diffuse"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES"$'\n'
    SPECS+="pop_uip"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES --pattern uip"$'\n'
    SPECS+="pop_nsip"$'\t'"$NP"$'\t'"$POP $LAPS $YOUNG $LES --pattern nsip"$'\n'
    SPECS+="pop_aged"$'\t'"$((NP / 2))"$'\t'"$POP $LAPS --p_vasc 0"$'\n'                 # vessels aged as in the first cohorts (0.3 and 0.3)
    SPECS+="pop_aged_diffuse"$'\t'"$((NP / 2))"$'\t'"$POP $LAPS $LES"$'\n'
    SPECS+="pop_lap4"$'\t'"60"$'\t'"$POP $YOUNG $LES --lap_mean 4 --lap_sd 0"$'\n'
    SPECS+="pop_lap16"$'\t'"60"$'\t'"$POP $YOUNG $LES --lap_mean 16 --lap_sd 0"$'\n'
    SEV="--n 240 --seed 9500 --pseed 70000 --lo 0.12 --hi 0.88 --p_vasc 1.0 --a_med 12 --a_sig 0.7 --edv_max 152 $LAPS $YOUNG $COMMON"      # visits of 45 to 65 mmHg for the individual estimate
    SPECS+="pop_severe"$'\t'"240"$'\t'"$SEV"$'\n'
    SPECS+="pop_severe_uip"$'\t'"240"$'\t'"$SEV --pattern uip"$'\n'
    SPECS+="pop_severe_nsip"$'\t'"240"$'\t'"$SEV --pattern nsip"$'\n'
fi
EXTRA=$(mktemp)                               # tasks that are not cohorts
if [ "$WHAT" = flow ] || [ "$WHAT" = paper ]; then
    nf=70; [ "$LIMIT" -gt 0 ] && [ "$LIMIT" -lt "$nf" ] && nf=$LIMIT
    for i in $(seq 0 $((nf - 1))); do printf '%s src/exercise_response.py run --n 70 --i0 %d --i1 %d\n' "$PY" "$i" "$((i + 1))" >> "$EXTRA"; done
fi
if [ "$WHAT" = tree ] || [ "$WHAT" = paper ]; then
    nt=12; [ "$LIMIT" -gt 0 ] && [ "$LIMIT" -lt "$nt" ] && nt=$LIMIT
    for i in $(seq 0 $((nt - 1))); do printf '%s src/tree_size.py run --n 12 --i0 %d --i1 %d\n' "$PY" "$i" "$((i + 1))" >> "$EXTRA"; done
fi
[ -n "$SPECS" ] || [ -s "$EXTRA" ] || { echo "WHAT must be all, patterns, altitude, advanced, location, 3d, rv, mechanism, paired, ageing, scar, severe, sensitivity, flow, tree, paper or population" >&2; exit 1; }

TASKS=$(mktemp); trap 'rm -f "$TASKS" "$EXTRA"' EXIT
cat "$EXTRA" >> "$TASKS"
while IFS=$'\t' read -r tag n args; do
    [ -n "$tag" ] || continue
    [ "$LIMIT" -gt 0 ] && [ "$LIMIT" -lt "$n" ] && n=$LIMIT
    for i in $(seq 0 $((n - 1))); do          # one case per task: the workers stay balanced
        printf '%s src/ph_cohort.py run --tag %s %s --i0 %d --i1 %d\n' "$PY" "$tag" "$args" "$i" "$((i + 1))" >> "$TASKS"
    done
done <<< "$SPECS"

echo "$(wc -l < "$TASKS" | tr -d ' ') cases on $JOBS workers"
xargs -P "$JOBS" -I CMD bash -c 'CMD' < "$TASKS" > logs/cohorts_local.out 2>&1 || true
if grep -q "was written with other parameters" logs/cohorts_local.out; then        # a resumed cohort must not mix experiments
    grep "was written with other parameters" logs/cohorts_local.out | head -5 >&2
    echo "nothing was packed: cases already in $DIR come from other parameters" >&2; exit 1
fi

status=0
while IFS=$'\t' read -r tag n args; do
    [ -n "$tag" ] || continue
    [ "$LIMIT" -gt 0 ] && [ "$LIMIT" -lt "$n" ] && n=$LIMIT
    have=$(ls $DIR/${tag}_[0-9]*.tsv 2>/dev/null | wc -l | tr -d ' ')
    if [ "$have" -eq "$n" ]; then
        "$PY" -c "import sys; sys.path.insert(0,'src'); from cohort_io import pack; pack('$DIR','$tag')"
        echo "== $tag: $have cases, packed to $DIR/$tag.tsv.gz"
        [ "$LIMIT" -gt 0 ] || [ "$WHAT" = population ] || "$PY" src/ph_cohort.py analyze --tag "$tag" || true
    else
        echo "== $tag incomplete: $have of $n cases; run the script again to resume (see logs/cohorts_local.out)" >&2; status=1
    fi
done <<< "$SPECS"
if [ "$WHAT" = population ] && [ $status -eq 0 ]; then
    for c in "fit --boot ${BOOT:-40}" check findings export; do echo "== population.py $c"; "$PY" src/population.py $c || status=1; done
fi
if [ "$LIMIT" -eq 0 ]; then
    if [ "$WHAT" = sensitivity ] || [ "$WHAT" = paper ]; then
        "$PY" src/sensitivity.py --ref big2 --tags tau1.0 tau3.0 pv0.50 pv0.85 --labels 'T_les 1 y' 'T_les 3 y' '70% to 50%' '70% to 85%' || status=1
    fi
    if [ "$WHAT" = flow ] || [ "$WHAT" = paper ]; then "$PY" src/exercise_response.py analyze || status=1; fi
    if [ "$WHAT" = tree ] || [ "$WHAT" = paper ]; then "$PY" src/tree_size.py analyze || status=1; fi
fi
exit $status
