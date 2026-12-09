#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>

#include <math.h>
#include <stdint.h>
#include <string.h>

#ifdef __APPLE__
#include <mach/mach.h>
#endif

#ifdef __linux__
#include <stdio.h>
#include <sys/resource.h>
#include <unistd.h>
#endif

/* Layout published by BEDMatrix 2.0.4 in inst/include/BEDMatrix.h.
 * The R dispatcher restricts this path to that release and exact class. */
struct bed_mapping {
    int samples;
    int markers;
    uint8_t *data;
    size_t length;
};

SEXP gx_valid_bed(SEXP ptr, SEXP dims)
{
    void *address = R_ExternalPtrAddr(ptr);
    if (!address) return Rf_ScalarLogical(0);
    struct bed_mapping bed;
    memcpy(&bed, address, sizeof bed);
    int n = INTEGER(dims)[0], m = INTEGER(dims)[1];
    size_t stride = ((size_t) n + 3) / 4;
    return Rf_ScalarLogical(n > 0 && m > 0 &&
        bed.samples == n && bed.markers == m && bed.data &&
        (size_t) m <= (SIZE_MAX - 3) / stride &&
        bed.length == 3 + stride * m &&
        bed.data[0] == 0x6c && bed.data[1] == 0x1b && bed.data[2] == 0x01);
}

SEXP gx_available_memory(void)
{
    double bytes = R_PosInf;
#ifdef __APPLE__
    mach_port_t host = mach_host_self();
    vm_statistics64_data_t stats;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    vm_size_t page_size;
    if (host_page_size(host, &page_size) == KERN_SUCCESS &&
        host_statistics64(host, HOST_VM_INFO64, (host_info64_t) &stats, &count) == KERN_SUCCESS)
        bytes = ((double) stats.free_count + stats.inactive_count) * page_size;
    mach_port_deallocate(mach_task_self(), host);
#elif defined(__linux__)
    long pages = sysconf(_SC_AVPHYS_PAGES), page_size = sysconf(_SC_PAGESIZE);
    if (pages > 0 && page_size > 0) bytes = (double) pages * page_size;
    struct rlimit limit;
    if (page_size > 0 && getrlimit(RLIMIT_AS, &limit) == 0 && limit.rlim_cur != RLIM_INFINITY) {
        FILE *usage = fopen("/proc/self/statm", "r");
        if (usage) {
            unsigned long virtual_pages;
            if (fscanf(usage, "%lu", &virtual_pages) == 1)
                bytes = fmin(bytes, fmax(0, (double) limit.rlim_cur -
                    (double) virtual_pages * page_size));
            fclose(usage);
        }
    }
#endif
    return Rf_ScalarReal(bytes);
}

static void missing_error(void)
{
    Rf_error("M must not contain missing genotypes (NA or NaN). Clean the genotype data before PCA.");
}

static void genotype_error(void)
{
    Rf_error("M must be coded as 0, 1, or 2, with optional NA values.");
}

/* The first PLINK allele is the dosage used by BEDMatrix. */
static void center_bed_column(const uint8_t *src, double *z, int n,
                              double *p, int observed)
{
    static const uint8_t dosage[] = {2, 0, 1, 0};
    if (observed) {
        uint64_t alleles = 0;
        int i = 0;
        for (; i <= n - 4; i += 4) {
            unsigned code = src[i / 4];
            alleles += dosage[code & 3] + dosage[(code >> 2) & 3] +
                       dosage[(code >> 4) & 3] + dosage[code >> 6];
        }
        for (; i < n; ++i) {
            unsigned code = (src[i / 4] >> (2 * (i % 4))) & 3;
            alleles += dosage[code];
        }
        *p = (double) alleles / (2.0 * n);
    }
    double c = 2 * *p, values[] = {2 - c, 0, 1 - c, -c};
    int i = 0;
    for (; i <= n - 4; i += 4) {
        unsigned byte = src[i / 4];
        /* PLINK marks a missing call as 01. */
        if (byte & ~(byte >> 1) & 0x55) missing_error();
        z[i] = values[byte & 3];
        z[i + 1] = values[(byte >> 2) & 3];
        z[i + 2] = values[(byte >> 4) & 3];
        z[i + 3] = values[byte >> 6];
    }
    for (; i < n; ++i) {
        unsigned code = (src[i / 4] >> (2 * (i % 4))) & 3;
        if (code == 1) missing_error();
        z[i] = values[code];
    }
}

/* While validating, store each called dosage in the reusable tile. Observed
 * centering can then subtract the mean without extracting the source again. */
static void center_numeric_column(SEXP source, R_xlen_t offset, double *z, int n,
                                  double *p, int observed)
{
    const int *integers = TYPEOF(source) == INTSXP ? INTEGER(source) + offset : NULL;
    const double *doubles = integers ? NULL : REAL(source) + offset;
    double c = observed ? 0 : 2 * *p;
    uint64_t alleles = 0;
    for (int i = 0; i < n; ++i) {
        double value = integers ? integers[i] : doubles[i];
        if (integers ? value == NA_INTEGER : ISNAN(value)) missing_error();
        if (value != 0 && value != 1 && value != 2) genotype_error();
        z[i] = value - c;
        if (observed) alleles += (unsigned) value;
    }
    if (observed) {
        *p = (double) alleles / (2.0 * n);
        c = 2 * *p;
        for (int i = 0; i < n; ++i) z[i] -= c;
    }
}

/* Write into the private tile owned by this invocation of getGx. */
SEXP gx_center_block(SEXP source, SEXP source_first, SEXP first, SEXP freq,
                     SEXP obs, SEXP tile)
{
    int n = Rf_nrows(tile), b = Rf_ncols(tile);
    int offset = Rf_asInteger(source_first) - 1;
    int begin = Rf_asInteger(first) - 1;
    int observed = Rf_asLogical(obs);
    double *p = REAL(freq) + begin;
    double *z = REAL(tile);

    if (TYPEOF(source) == EXTPTRSXP) {
        struct bed_mapping bed;
        memcpy(&bed, R_ExternalPtrAddr(source), sizeof bed);
        size_t stride = ((size_t) n + 3) / 4;
        for (int j = 0; j < b; ++j)
            center_bed_column(bed.data + 3 + stride * (offset + j),
                              z + (R_xlen_t) n * j, n, p + j, observed);
    } else {
        if (TYPEOF(source) != INTSXP && TYPEOF(source) != REALSXP)
            Rf_error("M must be numeric and coded as 0, 1, or 2, with optional NA values.");
        if (Rf_nrows(source) != n || Rf_ncols(source) - offset < b)
            Rf_error("Unexpected genotype block dimensions.");
        for (int j = 0; j < b; ++j)
            center_numeric_column(source, (R_xlen_t) n * (offset + j),
                                  z + (R_xlen_t) n * j, n, p + j, observed);
    }
    R_CheckUserInterrupt();

    return R_NilValue;
}
