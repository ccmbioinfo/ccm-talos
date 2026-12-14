function fail(why) {
    printf "collapse.awk: row %d: %s: %s\n", NR, why, $0 > "/dev/stderr"
    failed = 1
    exit 1
}
function is_missing(cell) {
    return (cell == "" || cell == "." || cell == "NA" || cell == "nan" || cell == "NaN")
}
function set_dist(key, d, col,    dcell, dv) {
    dcell = $(col)
    if (is_missing(dcell)) {
        delete best_dist[key, d]
        return
    }
    if (dcell !~ /^-?[0-9]+$/) {
        fail("column " col " is not an integer distance")
    }
    dv = dcell + 0
    # SpliceAI2 uses -32761 as its missing-distance sentinel
    if (dv <= -32760) {
        delete best_dist[key, d]
        return
    }
    best_dist[key, d] = dv
}
function flush(    i, j, d, key, info, v) {
    for (i = 1; i <= n_keys; i++) {
        key = order[i]
        info = ""
        for (j = 1; j <= n_fields; j++) {
            if (!((key, j) in best)) continue
            v = best[key, j]
            # echtvar truncates value * 100: the nudge keeps 0.53 from being stored as 0.52
            if (v > 0) v += 0.003
            else if (v < 0) v -= 0.003
            else v = 0
            info = info (info == "" ? "" : ";") name[j] "=" sprintf("%.3f", v)
        }
        for (d = 1; d <= n_dists; d++) {
            if (!((key, d) in best_dist)) continue
            info = info (info == "" ? "" : ";") dist_name[d] "=" best_dist[key, d]
        }
        print chrom, pos, ".", key, ".", ".", (info == "" ? "." : info)
        written++
    }
    split("", order)
    split("", seen)
    split("", best)
    split("", best_dist)
    n_keys = 0
}
BEGIN {
    FS = OFS = "\t"
    n_fields = split(names, name, ",")
    n_dists = (dist_names != "" ? split(dist_names, dist_name, ",") : 0)
    pos = 0
}
NF != n_fields + n_dists + 5 { fail("not " (n_fields + n_dists + 5) " columns") }
$1 != chrom { fail("not a row of " chrom) }
$2 !~ /^[1-9][0-9]*$/ { fail("not a position") }
$2 + 0 < pos { fail("position below the previous row's " pos) }
$2 + 0 > pos { flush(); pos = $2 + 0 }
$3 !~ /^[ACGT]+$/ || $4 !~ /^[ACGT]+$/ {
    # echtvar would encode any other base as T
    if (skipped++ < 10) printf "collapse.awk: skipping non-ACGT allele: %s\n", $0 > "/dev/stderr"
    next
}
{
    key = $3 OFS $4
    if (!(key in seen)) { seen[key] = 1; order[++n_keys] = key }
    for (j = 1; j <= n_fields; j++) {
        cell = $(j + 5)
        if (is_missing(cell)) continue
        if (cell !~ /^-?[01](\.[0-9][0-9]?)?$/ || cell + 0 > 1 || cell + 0 < -1) {
            fail("column " (j + 5) " is not a two-decimal value in [-1, 1]")
        }
        v = cell + 0
        av = (v < 0 ? -v : v)
        # score columns 2..5 (donor_gain, donor_loss, acceptor_gain, acceptor_loss) pair with distance columns 1..4
        d = (j >= 2 && (j - 1) <= n_dists) ? (j - 1) : 0
        if (!((key, j) in best)) {
            best[key, j] = v
            if (d) set_dist(key, d, 5 + n_fields + d)
            continue
        }
        b = best[key, j]
        ab = (b < 0 ? -b : b)
        if (av > ab) {
            best[key, j] = v
            if (d) set_dist(key, d, 5 + n_fields + d)
        } else if (av == ab && d && !((key, d) in best_dist)) {
            set_dist(key, d, 5 + n_fields + d)
        }
    }
}
END {
    if (failed) exit 1
    flush()
    printf "collapse.awk: %d records, %d rows skipped for non-ACGT alleles\n", written, skipped > "/dev/stderr"
    print written + 0 > count_file
}
