//! algo/blast/proteinkmer: an index of the KMERs of a protein database, and searches that take from it the sequences to run blastp on.
//!
//! None of NCBI's programs uses this.
use ncbi_toolkit::corelib::ncbiexpt::CException;

pub mod blastkmer;
pub mod blastkmerindex;
pub mod blastkmeroptions;
pub mod blastkmerresults;
pub mod blastkmerutils;
pub mod kblastapi;
pub mod mhfile;
mod pearson;

/// `#pragma omp parallel for num_threads(num_threads)`: contiguous parts of the indices for each thread. The results come in order of
/// the index. The original ends the program if a thread throws, and without OpenMP (as with Apple's compiler) it throws the first
/// exception, which this returns.
fn omp_parallel_for<T: Send>(num_threads: i32, n: i32, body: impl Fn(i32) -> Result<T, CException> + Sync) -> Result<Vec<T>, CException> {
    let num_threads = num_threads.clamp(1, n.max(1));
    if num_threads == 1 {
        return (0..n).map(body).collect();
    }
    let (size, rest) = (n / num_threads, n % num_threads);
    let parts: Vec<Result<Vec<T>, CException>> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..num_threads)
            .map(|t| {
                let start = t * size + t.min(rest);
                let stop = start + size + (t < rest) as i32;
                let body = &body;
                scope.spawn(move || (start..stop).map(body).collect())
            })
            .collect();
        threads.into_iter().map(|t| t.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    });
    let mut retval = Vec::new();
    for part in parts {
        retval.extend(part?);
    }
    Ok(retval)
}
