//! algo/blast/api/winmask_filter: masks nucleotide queries by the word counts of a genome.
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::sseqloc::*;
use crate::algo::winmask::seq_masker::{CSeqMasker, TMaskList};
use ncbi_toolkit::corelib::ncbi_param::g_get_config_string;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDir, CFile};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::seq_loc::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::sync::{Arc, Mutex, MutexGuard};

/// Window masker files are assumed to have this name
const s_WINDOW_MASKER_STAT_FILE_NAME: &str = "wmasker.obinary";
/// The path to window masker files, if the program sets it
static s_WINDOW_MASKER_PATH: Mutex<string> = Mutex::new(string::new());

fn x_path() -> MutexGuard<'static, string> {
    s_WINDOW_MASKER_PATH.lock().unwrap_or_else(|e| e.into_inner())
}

/// This function initializes the path to the window masker files: 0 on success, 1 if it isn't a directory.
pub fn window_masker_path_init(window_masker_path: &string) -> i32 {
    if !CDir::exists(window_masker_path) {
        return 1;
    }
    *x_path() = window_masker_path.clone();
    0
}

/// Reset the window masker path set by the previous function
pub fn window_masker_path_reset() {
    x_path().clear();
}

pub fn window_masker_path_get() -> string {
    x_path().clone()
}

/// Build a CSeqMasker, all of whose thresholds come from the file.
fn s_build_seq_masker(lstat: &string) -> Result<CSeqMasker, CException> {
    let arg_window_size = 0; // [allow setting of this field?]
    let arg_window_step = 1;
    let arg_unit_step = 1;
    let arg_textend = 0; // [allow setting of this field?]
    let arg_cutoff_score = 0; // [allow setting of this field?]
    let arg_max_score = 0; // [allow setting of this field?]
    let arg_min_score = 0; // [allow setting of this field?]
    let arg_set_max_score = 0; // [allow setting of this field?]
    let arg_set_min_score = 0; // [allow setting of this field?]
    let arg_merge_pass = false;
    let arg_merge_cutoff_score = 0;
    let arg_abs_merge_cutoff_dist = 0;
    let arg_mean_merge_cutoff_dist = 0;
    let arg_merge_unit_step = 0;
    let arg_trigger = b"mean".to_vec();
    let tmin_count = 0;
    let arg_discontig = false;
    let arg_pattern = 0;

    // enable/disable some kind of optimization
    let arg_use_ba = true;

    // Get a sequence masker.
    let masker = CSeqMasker::new(
        lstat,
        arg_window_size,
        arg_window_step,
        arg_unit_step,
        arg_textend,
        arg_cutoff_score,
        arg_max_score,
        arg_min_score,
        arg_set_max_score,
        arg_set_min_score,
        arg_merge_pass,
        arg_merge_cutoff_score,
        arg_abs_merge_cutoff_dist,
        arg_mean_merge_cutoff_dist,
        arg_merge_unit_step,
        &arg_trigger,
        tmin_count,
        arg_discontig,
        arg_pattern,
        arg_use_ba,
        -1.0,
        -1.0,
        -1.0,
        -1.0,
    );
    match masker {
        Ok(masker) => Ok(masker),
        Err(e) => NCBI_THROW!(CBlastException, eSetup, e.what()),
    }
}

fn s_build_masked_ranges(masks: &TMaskList, seqloc: &CSeq_loc, query_id: &CSeq_id, mqr: Option<&mut TMaskedQueryRegions>, psl: Option<&mut Option<Arc<CSeq_loc>>>) -> Result<(), CException> {
    let query_start = seqloc.get_start(eExtreme_Positional)?;
    let ivals: Vec<CSeq_interval> = masks.iter().map(|pr| CSeq_interval::new(query_id, query_start.wrapping_add(pr.0), query_start.wrapping_add(pr.1), eNa_strand_both)).collect();

    if let Some(mqr) = mqr {
        for ival in &ivals {
            mqr.push(CSeqLocInfo::new(ival.clone(), eFramePlus1)?);
            mqr.push(CSeqLocInfo::new(ival.clone(), eFrameMinus1)?);
        }
    }
    if let Some(psl) = psl {
        if !ivals.is_empty() {
            let mut loc = psl.take().map(Arc::unwrap_or_clone).unwrap_or_default();
            match &mut loc {
                CSeq_loc::e_Packed_int(ints) => ints.0.extend(ivals),
                // SetPacked_int() drops a location of another kind
                _ => loc = CSeq_loc::e_Packed_int(CPacked_seqint(ivals)),
            }
            *psl = Some(Arc::new(loc));
        }
        if let Some(loc) = psl {
            const kTopFlags: TOpFlags = fStrand_Ignore | fMerge_All | fSort;
            let mut tmp = loc.merge(kTopFlags)?;
            tmp.change_to_packed_int()?;
            *psl = Some(Arc::new(tmp));
        }
    }
    Ok(())
}

/// `Blast_FindWindowMaskerLoc(CBlastQueryVector&, const CBlastOptions*)`
pub fn blast_find_window_masker_loc_vector_options(query: &CBlastQueryVector, opts: &CBlastOptions) -> Result<(), CException> {
    if let Some(db) = opts.get_window_masker_database() {
        blast_find_window_masker_loc_vector(query, &db.to_bytes().to_vec())
    } else if opts.get_window_masker_tax_id() != 0 {
        blast_find_window_masker_loc_tax_id_vector(query, opts.get_window_masker_tax_id())
    } else {
        Ok(())
    }
}

/// `Blast_FindWindowMaskerLoc(TSeqLocVector&, const CBlastOptions*)`
pub fn blast_find_window_masker_loc_options(query: &TSeqLocVector, opts: &CBlastOptions) -> Result<(), CException> {
    if let Some(db) = opts.get_window_masker_database() {
        blast_find_window_masker_loc(query, &db.to_bytes().to_vec())
    } else if opts.get_window_masker_tax_id() != 0 {
        blast_find_window_masker_loc_tax_id(query, opts.get_window_masker_tax_id())
    } else {
        Ok(())
    }
}

/// `Blast_FindWindowMaskerLoc(CBlastQueryVector&, const string&)`: these masks replace all others.
pub fn blast_find_window_masker_loc_vector(queries: &CBlastQueryVector, lstat: &string) -> Result<(), CException> {
    let masker = s_build_seq_masker(lstat)?;
    for j in 0..queries.size() {
        // Get SeqVector, query Seq-id, and range.
        let query = queries.get_blast_search_query(j);
        let seqloc = query.get_query_seq_loc();
        let psv = CSeqVector::from_loc(seqloc, queries.get_scope(j), EVectorCoding::eCoding_Iupac, eNa_strand_plus)?;
        let query_seq_id = deref(seqloc.get_id())?;

        // Mask the query.
        let pos_masks = masker.mask(&psv)?;
        let mut mqr = TMaskedQueryRegions::default();
        s_build_masked_ranges(&pos_masks, seqloc, query_seq_id, Some(&mut mqr), None)?;
        query.set_masked_regions(mqr);
    }
    Ok(())
}

/// `Blast_FindWindowMaskerLoc(TSeqLocVector&, const string&)`: adds to the masks.
pub fn blast_find_window_masker_loc(queries: &TSeqLocVector, lstat: &string) -> Result<(), CException> {
    let masker = s_build_seq_masker(lstat)?;
    for query in queries {
        // Get SeqVector, query Seq-id, and range.
        let psv = CSeqVector::from_loc(&query.seqloc, &query.scope, EVectorCoding::eCoding_Iupac, eNa_strand_plus)?;
        let query_seq_id = deref(query.seqloc.get_id())?;

        // Mask the query.
        let pos_masks = masker.mask(&psv)?;
        let mut mask = query.mask();
        s_build_masked_ranges(&pos_masks, &query.seqloc, query_seq_id, None, Some(&mut mask))?;
        query.set_mask(mask);

        // The original does this to the first query each time, not to query j.
        if let Some(mut mask) = queries[0].mask() {
            let loc = Arc::make_mut(&mut mask);
            if !matches!(loc, CSeq_loc::e_Packed_int(_)) {
                *loc = CSeq_loc::e_Packed_int(CPacked_seqint::default());
            }
            if let CSeq_loc::e_Packed_int(seqint_list) = loc {
                for itr in &mut seqint_list.0 {
                    if matches!(itr.strand, Some(eNa_strand_unknown | eNa_strand_both | eNa_strand_plus)) {
                        itr.strand = None;
                    }
                }
            }
            queries[0].set_mask(Some(mask));
        }
    }
    Ok(())
}

/// Find the path to the window masker files, first checking the environment variable WINDOW_MASKER_PATH, then the section
/// WINDOW_MASKER, label WINDOW_MASKER_PATH in the NCBI configuration file. If not found in either location, use the current
/// working directory
fn s_find_path_to_wm() -> string {
    let retval = window_masker_path_get();
    if !retval.is_empty() {
        return retval;
    }
    let retval = g_get_config_string("WINDOW_MASKER", "WINDOW_MASKER_PATH", "WINDOW_MASKER_PATH", "");
    if retval.is_empty() { CDir::get_cwd() } else { retval }
}

/// `WindowMaskerTaxidToDb(window_masker_path, taxid)`: empty if there is no file for it.
pub fn window_masker_taxid_to_db_path(window_masker_path: &string, taxid: i32) -> string {
    let binpath = STR!(window_masker_path, "/", taxid.to_string(), "/", s_WINDOW_MASKER_STAT_FILE_NAME);
    if CFile::new(&binpath).exists() { binpath } else { string::new() }
}

/// Get the windowmasker file path for a given taxid.
pub fn window_masker_taxid_to_db(taxid: i32) -> string {
    window_masker_taxid_to_db_path(&s_find_path_to_wm(), taxid)
}

fn blast_find_window_masker_loc_tax_id_vector(queries: &CBlastQueryVector, taxid: i32) -> Result<(), CException> {
    blast_find_window_masker_loc_vector(queries, &window_masker_taxid_to_db(taxid))
}

fn blast_find_window_masker_loc_tax_id(queries: &TSeqLocVector, taxid: i32) -> Result<(), CException> {
    blast_find_window_masker_loc(queries, &window_masker_taxid_to_db(taxid))
}

/// The names in a directory that match `*`, or `*.*` if `dot`
fn x_entries(path: &string, dot: bool) -> Vec<string> {
    let Ok(dir) = std::fs::read_dir(std::ffi::OsStr::from_bytes(path)) else {
        return vec![];
    };
    dir.flatten().map(|e| e.file_name().into_vec()).filter(|n| !dot || n.contains(&b'.')).collect()
}

/// This function returns a list of NCBI taxonomy IDs for which there exists windowmasker masking data to support organism
/// specific filtering.
pub fn get_tax_id_with_window_masker_support(supported_taxids: &mut BTreeSet<i32>) {
    supported_taxids.clear();
    let wmpath = s_find_path_to_wm();
    let is_file = |x: string| CFile::new(&x).exists();
    let taxid = |x: &string| ncbi_toolkit::corelib::ncbistr::NStr::string_to_int(x, 0, 10).unwrap_or(0);
    let dirs = x_entries(&wmpath, false);
    for d in &dirs {
        if is_file(STR!(&wmpath, "/", d, "/", s_WINDOW_MASKER_STAT_FILE_NAME)) {
            supported_taxids.insert(taxid(d));
        }
    }
    if supported_taxids.is_empty() {
        // `s_OldGetTaxIdWithWindowMaskerSupport`: with a directory per build of the genome
        for d in &dirs {
            let dir = STR!(&wmpath, "/", d);
            if x_entries(&dir, true).iter().any(|b| is_file(STR!(&dir, "/", b, "/", s_WINDOW_MASKER_STAT_FILE_NAME))) {
                supported_taxids.insert(taxid(d));
            }
        }
    }
}
