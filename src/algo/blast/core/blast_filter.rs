//! Port of `include/algo/blast/core/blast_filter.h` and `src/algo/blast/core/blast_filter.c` (NCBI BLAST+ 2.17.0).

use ncbi_toolkit::objtools::align_format::align_format_util::snprintf_double;
use core::ffi::{CStr, c_char, c_long};
use std::ffi::CString;
use core::ptr::null_mut;
use libc::{atoi, sscanf};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastMaskLoc, BlastSeqLoc, CODON_LENGTH, NUM_FRAMES, SSeqRange, end_of, ranges, ranges_mut};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevError, kBlastMessageNoContext};
use crate::algo::blast::core::blast_options::{SBlastFilterOptions, SDustOptions, SRepeatFilterOptions, SSegOptions, SWindowMaskerOptions, eEmpty, kDustLevel, kDustLinker, kDustWindow, s_blast_filter_options_mask_at_hash, s_blast_filter_options_new, s_blast_filter_options_validate, s_dust_options_new, s_repeat_filter_options_new, s_seg_options_new, s_window_masker_options_new};
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeMapping};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_get_query_length};
use crate::algo::blast::core::blast_setup::blast_seq_loc_restrict_to_interval;
use crate::algo::blast::core::blast_seg::{kSegHicut, kSegLocut, kSegWindow, seg_parameters_new_aa, seq_buffer_seg};
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_number_of_contexts};
use crate::algo::blast::core::c_array::{CArray, CText, TextRef};
use ncbi_toolkit::c_compat::qsort_slice;
use crate::algo::blast::core::jumper::filter_queries_for_mapping;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, NULLB, TRUE, blast_mem_dup};

// ===== include/algo/blast/core/blast_filter.h =====

/// Repeats filtering default options.
/// Default e-value threshold, keep for C toolkit
pub const REPEATS_SEARCH_EVALUE: f64 = 0.1;

/// Default score cutoff
pub const REPEATS_SEARCH_MINSCORE: i32 = 26;

/// Default mismatch penalty
pub const REPEATS_SEARCH_PENALTY: i32 = -1;

/// Default match reward
pub const REPEATS_SEARCH_REWARD: i32 = 1;

/// Default gap opening cost
pub const REPEATS_SEARCH_GAP_OPEN: i32 = 2;

/// Default gap extension cost
pub const REPEATS_SEARCH_GAP_EXTEND: i32 = 1;

/// Default word size
pub const REPEATS_SEARCH_WORD_SIZE: i32 = 11;

/// Default X-dropoff for ungapped
/// extension
pub const REPEATS_SEARCH_XDROP_UNGAPPED: i32 = 40;

/// Default X-dropoff for gapped
/// extension with traceback
pub const REPEATS_SEARCH_XDROP_FINAL: i32 = 90;

/// Default filter string -
/// no filtering
pub const REPEATS_SEARCH_FILTER_STRING: &core::ffi::CStr = c"F";

/// Largest gap allowed to be filled between repeat mask intervals
pub const REPEAT_MASK_LINK_VALUE: i32 = 5;

// ===== src/algo/blast/core/blast_filter.c =====

/// Determines whether this is a nucleotide query and whether this a minus strand or not
///
/// @param is_na the query is nucleotide
/// @param context offset in the QueryInfo array
/// @return TRUE if this is minus strand
#[inline]
pub extern "C-unwind" fn blast_is_reverse_strand(is_na: Boolean, context: i32) -> Boolean {
    (is_na != 0 && context & 1 != 0) as Boolean
}

/// Constants
pub const kNuclMask: u8 = 14;

pub const kProtMask: u8 = 21;

/// Allowed length of the filtering options string.
pub const BLASTOPTIONS_BUFFER_SIZE: i32 = 128;

/// Copies filtering commands for one filtering algorithm from "instructions" to
/// "buffer".
/// ";" is a delimiter for the commands for different algorithms, so it stops
/// copying when a ";" is found.
/// Example filtering string: "m L; R -d rodents.lib"
/// @param instructions filtering commands [in]
/// @param buffer filled with filtering commands for one algorithm. [out]
pub unsafe extern "C-unwind" fn s_load_options_to_buffer(
    instructions: *const c_char,
    buffer: *mut c_char,
) -> *const c_char {
    let mut not_started: Boolean = TRUE;
    let mut buffer_ptr: *mut c_char;
    let mut ptr: *const c_char;
    let mut index: i32;

    ptr = instructions;
    buffer_ptr = buffer;
    index = 0;
    while index < BLASTOPTIONS_BUFFER_SIZE && *ptr != NULLB {
        if *ptr == b';' as c_char {
            /* ";" is a delimiter for different filtering algorithms. */
            ptr = ptr.add(1);
            break;
        }
        /* Remove blanks at the beginning. */
        if not_started != 0 && *ptr == b' ' as c_char {
            ptr = ptr.add(1);
        } else {
            not_started = FALSE;
            *buffer_ptr = *ptr;
            buffer_ptr = buffer_ptr.add(1);
            ptr = ptr.add(1);
        }
        index += 1;
    }

    *buffer_ptr = NULLB;

    if not_started == FALSE {
        /* Remove trailing blanks. */
        buffer_ptr = buffer_ptr.sub(1);
        while *buffer_ptr == b' ' as c_char && buffer_ptr > buffer {
            *buffer_ptr = NULLB;
            buffer_ptr = buffer_ptr.sub(1);
        }
    }

    ptr
}

/// Parses repeat filtering options string.
/// @param repeat_options Input character string [in]
/// @param dbname Database name for repeats filtering [out]
pub extern "C-unwind" fn s_parse_repeat_options(
    repeat_options: Option<TextRef>,
    dbname: &mut Option<CText>,
) -> i16 {
    *dbname = repeat_options.and_then(|o| o.after(b"-d")).map(CText::from);
    0
}

/// Parses window masker options string.
/// @param winmask_options Input character string [in]
/// @param dbname Database name for window masker filtering [out]
/// @param taxid Taxonomic ID for window masker filtering [out]
pub extern "C-unwind" fn s_parse_window_masker_options(
    winmask_options: Option<TextRef>,
    dbname: &mut Option<CText>,
    taxid: &mut i32,
) -> i16 {
    *dbname = None;

    let Some(winmask_options) = winmask_options else {
        return 0;
    };

    if let Some(ptr) = winmask_options.after(b"-d") {
        let name = ptr.to_bytes().split(|&c| c == b' ' || c == b'\t').next().unwrap_or_default();
        *dbname = Some(name.into());
    } else if let Some(ptr) = winmask_options.after(b"-t") {
        // SAFETY: it is a string
        *taxid = unsafe { atoi(ptr.as_ptr()) };
    }

    0
}

/// Parses options used for dust.
/// @param ptr buffer containing instructions. [in]
/// @param level sets level for dust. [out]
/// @param window sets window for dust [out]
/// @param linker sets linker for dust. [out]
pub extern "C-unwind" fn s_parse_dust_options(
    ptr: TextRef,
    level: &mut i32,
    window: &mut i32,
    linker: &mut i32,
) -> i16 {
    let text = ptr.get().to_bytes_with_nul();
    let mut at: usize = 0;
    let mut buffer: [c_char; BLASTOPTIONS_BUFFER_SIZE as usize] = [0; BLASTOPTIONS_BUFFER_SIZE as usize];
    let mut arg: i32;
    let mut index: i32;
    let mut index1: i32;
    let mut window_pri: i32 = -1;
    let mut linker_pri: i32 = -1;
    let mut level_pri: i32 = -1;

    arg = 0;
    index1 = 0;
    index = 0;
    while index < BLASTOPTIONS_BUFFER_SIZE {
        if text[at] == b' ' || text[at] == 0 {
            let mut tmplong: c_long = 0;
            buffer[index1 as usize] = NULLB;
            index1 = 0;
            match arg {
                0 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong) };
                    level_pri = tmplong as i32;
                }
                1 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong) };
                    window_pri = tmplong as i32;
                }
                2 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong) };
                    linker_pri = tmplong as i32;
                }
                _ => {}
            }

            arg += 1;
            while text[at] == b' ' {
                at += 1;
            }

            /* end of the buffer. */
            if text[at] == 0 {
                break;
            }
        } else {
            buffer[index1 as usize] = text[at] as c_char;
            at += 1;
            index1 += 1;
        }
        index += 1;
    }
    if arg != 0 && arg != 3 {
        return 1;
    }

    *level = level_pri;
    *window = window_pri;
    *linker = linker_pri;

    0
}

/// parses a string to set three seg options.
/// @param ptr buffer containing instructions [in]
/// @param window returns "window" for seg algorithm. [out]
/// @param locut returns "locut" for seg. [out]
/// @param hicut returns "hicut" for seg. [out]
pub extern "C-unwind" fn s_parse_seg_options(
    ptr: TextRef,
    window: &mut i32,
    locut: &mut f64,
    hicut: &mut f64,
) -> i16 {
    let text = ptr.get().to_bytes_with_nul();
    let mut at: usize = 0;
    let mut buffer: [c_char; BLASTOPTIONS_BUFFER_SIZE as usize] = [0; BLASTOPTIONS_BUFFER_SIZE as usize];
    let mut arg: i32;
    let mut index: i32;
    let mut index1: i32;

    arg = 0;
    index1 = 0;
    index = 0;
    while index < BLASTOPTIONS_BUFFER_SIZE {
        if text[at] == b' ' || text[at] == 0 {
            let mut tmplong: c_long = 0;
            let mut tmpdouble: f64 = 0.0;
            buffer[index1 as usize] = NULLB;
            index1 = 0;
            match arg {
                0 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong) };
                    *window = tmplong as i32;
                }
                1 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%le".as_ptr(), &raw mut tmpdouble) };
                    *locut = tmpdouble;
                }
                2 => {
                    // SAFETY: the buffer has a string, and the format is for this number
                    unsafe { sscanf(buffer.as_mut_ptr(), c"%le".as_ptr(), &raw mut tmpdouble) };
                    *hicut = tmpdouble;
                }
                _ => {}
            }

            arg += 1;
            while text[at] == b' ' {
                at += 1;
            }

            /* end of the buffer. */
            if text[at] == 0 {
                break;
            }
        } else {
            buffer[index1 as usize] = text[at] as c_char;
            at += 1;
            index1 += 1;
        }
        index += 1;
    }
    if arg != 0 && arg != 3 {
        return 1;
    }

    0
}

pub extern "C-unwind" fn blast_filtering_options_to_string(
    filtering_options: Option<&SBlastFilterOptions>,
) -> Option<CText> {
    let Some(filtering_options) = filtering_options else {
        return Some(c"F".into());
    };
    /* The original prints numbers to a buffer of 24 characters, the last of which is 0 */
    let buffer = |text: String| text.as_bytes()[..text.len().min(23)].to_vec();

    let mut retval: Vec<u8> = Vec::with_capacity(64); /* Usually this will suffice */

    if let Some(dust_options) = &filtering_options.dust_options {
        if dust_options.level == kDustLevel
            && dust_options.window == kDustWindow
            && dust_options.linker == kDustLinker
        {
            retval.extend(b"L;");
        } else {
            retval.extend(buffer(format!(
                "D {} {} {};",
                dust_options.level, dust_options.window, dust_options.linker
            )));
        }
    }

    if let Some(seg_options) = &filtering_options.seg_options {
        if seg_options.window == kSegWindow
            && seg_options.locut == kSegLocut
            && seg_options.hicut == kSegHicut
        {
            retval.extend(b"L;");
        } else {
            let number = |x: f64| String::from_utf8_lossy(&snprintf_double(c"%1.1f", x)).into_owned();
            retval.extend(buffer(format!(
                "S {} {} {};",
                seg_options.window,
                number(seg_options.locut),
                number(seg_options.hicut)
            )));
        }
    }

    if let Some(repeat_filter_options) = &filtering_options.repeat_filter_options {
        if let Some(database) = &repeat_filter_options.database {
            retval.extend(b"R -d ");
            retval.extend(database.to_bytes());
            retval.extend(b";");
        } else {
            retval.extend(b"R;");
        }
    }

    if let Some(window_masker_options) = &filtering_options.window_masker_options {
        if window_masker_options.taxid != 0 {
            retval.extend(buffer(format!("W -t {};", window_masker_options.taxid)));
        } else if let Some(database) = &window_masker_options.database {
            retval.extend(b"W -d ");
            retval.extend(database.to_bytes());
            retval.extend(b";");
        }
    }

    /* Mask at hash is a modifier for other filtering options, as such it
     * doesn't make sense to apply it by itself. We still need to set "m" in a
     * filter string (WB-391, WB-394). It can be modified into "mF" or "mL" or
     * whatever is decided to be the conventional meaning */
    if s_blast_filter_options_mask_at_hash(Some(filtering_options)) != 0 {
        retval.extend(b"m;");
    }

    if retval.is_empty() {
        retval.extend(b"F");
    }
    Some(retval.as_slice().into())
}

/// Produces SBlastFilterOptions from a string that has been traditionally supported
/// in blast.
/// @param program_number Type of BLAST program [in]
/// @param instructions the string describing the filtering to be done [in]
/// @param filtering_options the structure to be filled in [out]
/// @param blast_message optional field for error messages [out]
/// @return zero on success
pub fn blast_filtering_options_from_string(
    program_number: EBlastProgramType,
    instructions: Option<TextRef>,
    filtering_options: &mut Option<Box<SBlastFilterOptions>>,
    mut blast_message: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let mut mask_at_hash: Boolean = FALSE; /* the default. */
    let mut status: i16 = 0;
    let mut seg_options: Option<Box<SSegOptions>> = None;
    let mut dust_options: Option<Box<SDustOptions>> = None;
    let mut repeat_options: Option<Box<SRepeatFilterOptions>> = None;
    let mut winmask_options: Option<Box<SWindowMaskerOptions>> = None;

    *filtering_options = None;
    if let Some(blast_message) = blast_message.as_deref_mut() {
        blast_message.clear();
    }

    let Some(instructions) = instructions.filter(|i| !i.is("F")) else {
        s_blast_filter_options_new(filtering_options, eEmpty);
        return status;
    };

    let text = instructions.get().to_bytes_with_nul();
    let mut ptr: usize = 0;
    let mut memory: Vec<u8> = vec![0; text.len()];
    /* the options of the letter before `at`, and where they end */
    let mut load = |at: usize| {
        // SAFETY: both are strings of this length, and the options are shorter than the text
        let end = unsafe {
            s_load_options_to_buffer(text[at..].as_ptr().cast(), memory.as_mut_ptr().cast()).offset_from(text.as_ptr().cast())
        };
        (CString::from(CStr::from_bytes_until_nul(&memory).unwrap_or_default()), end as usize)
    };
    let error = |buffer: &CStr, blast_message: Option<&mut Vec<Blast_Message>>| {
        let error_buffer = [b"Error parsing filter string: ", buffer.to_bytes()].concat();
        if blast_message.is_some() {
            blast_message_write(
                blast_message,
                eBlastSevError,
                kBlastMessageNoContext,
                &CString::new(error_buffer).unwrap_or_default(),
            );
        }
    };
    /* allow old-style filters when m cannot be followed by the ';' */
    if text.starts_with(b"m ") {
        mask_at_hash = TRUE;
        ptr += 2;
    }

    while text[ptr] != 0 {
        if text[ptr] == b'S' {
            s_seg_options_new(&mut seg_options);
            let (buffer, end) = load(ptr + 1);
            ptr = end;
            if !buffer.is_empty() {
                let mut window: i32 = 0;
                let mut locut: f64 = 0.0;
                let mut hicut: f64 = 0.0;
                status = s_parse_seg_options(buffer.as_c_str().into(), &mut window, &mut locut, &mut hicut);
                if status != 0 {
                    error(&buffer, blast_message);
                    return status;
                }
                seg_options = Some(Box::new(SSegOptions { window, locut, hicut }));
            }
        } else if text[ptr] == b'D' {
            s_dust_options_new(&mut dust_options);
            let (buffer, end) = load(ptr + 1);
            ptr = end;
            if !buffer.is_empty() {
                let mut window: i32 = 0;
                let mut level: i32 = 0;
                let mut linker: i32 = 0;
                status = s_parse_dust_options(buffer.as_c_str().into(), &mut level, &mut window, &mut linker);
                if status != 0 {
                    error(&buffer, blast_message);
                    return status;
                }
                dust_options = Some(Box::new(SDustOptions { level, window, linker }));
            }
        } else if text[ptr] == b'R' {
            s_repeat_filter_options_new(&mut repeat_options);
            let (buffer, end) = load(ptr + 1);
            ptr = end;
            if !buffer.is_empty() {
                let mut dbname: Option<CText> = None;
                status = s_parse_repeat_options(Some(buffer.as_c_str().into()), &mut dbname);
                if status != 0 {
                    error(&buffer, blast_message);
                    return status;
                }
                if let Some(repeat_options) = repeat_options.as_mut().filter(|_| dbname.is_some()) {
                    repeat_options.database = dbname;
                }
            }
        } else if text[ptr] == b'W' {
            s_window_masker_options_new(&mut winmask_options);

            let (buffer, end) = load(ptr + 1);
            ptr = end;
            if !buffer.is_empty() {
                let mut dbname: Option<CText> = None;
                let mut taxid: i32 = 0;

                status = s_parse_window_masker_options(Some(buffer.as_c_str().into()), &mut dbname, &mut taxid);
                if status != 0 {
                    error(&buffer, blast_message);
                    return status;
                }
                if let Some(winmask_options) = &mut winmask_options {
                    if dbname.is_some() {
                        winmask_options.database = dbname;
                    }
                    if taxid != 0 {
                        winmask_options.taxid = taxid;
                    }
                }
            }
        } else if text[ptr] == b'L' || text[ptr] == b'T' {
            /* do low-complexity filtering; dust for blastn, otherwise seg.*/
            if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
                s_dust_options_new(&mut dust_options);
            } else {
                s_seg_options_new(&mut seg_options);
            }
            ptr += 1;
        } else if text[ptr] == b'm' {
            mask_at_hash = TRUE;
            ptr += 1;
        } else {
            /* Nothing applied */
            ptr += 1;
        }
    }

    status = s_blast_filter_options_new(filtering_options, eEmpty);
    if let Some(filtering_options) = filtering_options {
        filtering_options.dust_options = dust_options;
        filtering_options.seg_options = seg_options;
        filtering_options.repeat_filter_options = repeat_options;
        filtering_options.window_masker_options = winmask_options;
        filtering_options.mask_at_hash = mask_at_hash;
    }

    status
}

pub fn blast_seq_loc_new(head: &mut Option<Box<BlastSeqLoc>>, from: i32, to: i32) {
    blast_seq_loc_append(head, Some(BlastSeqLoc::new(from, to)));
}

pub fn blast_seq_loc_append(head: &mut Option<Box<BlastSeqLoc>>, node: Option<Box<BlastSeqLoc>>) {
    if node.is_some() {
        *end_of(head) = node;
    }
}

/// Calculates number of links in a chain of BlastSeqLoc's.
/// @param var Chain of BlastSeqLoc structures [in]
/// @return Number of links in the chain.
pub extern "C-unwind" fn s_blast_seq_loc_len(var: Option<&BlastSeqLoc>) -> i32 {
    ranges(var).count() as i32
}

/// Converts a BlastSeqLoc list to an array of pointers, each pointing to an
/// element of the list passed in to this function and the last element points
/// to NULL
/// @param list List to convert to an array of pointers [in]
/// @param count number of elements populated in the array [out]
pub fn s_blast_seq_loc_list_to_array_of_pointers(mut list: Option<Box<BlastSeqLoc>>) -> Vec<Box<BlastSeqLoc>> {
    if list.is_none() {
        return vec![];
    }

    let mut retval = Vec::with_capacity(s_blast_seq_loc_len(list.as_deref()) as usize);
    while let Some(mut loc) = list {
        list = loc.next.take();
        retval.push(loc);
    }
    retval
}

/// Reverse elements in the list
/// @param head pointer to pointer to the head of the list. [in|out]
/// (this is not declared static so that it can be tested in the unit tests
pub extern "C-unwind" fn blast_seq_loc_list_reverse(head: &mut Option<Box<BlastSeqLoc>>) {
    for mut loc in s_blast_seq_loc_list_to_array_of_pointers(head.take()) {
        loc.next = head.take();
        *head = Some(loc);
    }
}

pub extern "C-unwind" fn blast_seq_loc_list_dup(head: Option<&BlastSeqLoc>) -> Option<Box<BlastSeqLoc>> {
    let mut retval = None;
    let mut retval_tail = &mut retval;
    for ssr in ranges(head) {
        let mut node = None;
        blast_seq_loc_new(&mut node, ssr.left, ssr.right);
        retval_tail = end_of(retval_tail);
        blast_seq_loc_append(retval_tail, node);
    }
    retval
}

pub extern "C-unwind" fn blast_mask_loc_new(total: i32) -> Box<BlastMaskLoc> {
    Box::new(BlastMaskLoc { total_size: total, seqloc_array: (total > 0).then(|| CArray::with_defaults(total as usize)) })
}

pub extern "C-unwind" fn blast_mask_loc_dup(mask_loc: Option<&BlastMaskLoc>) -> Option<Box<BlastMaskLoc>> {
    let mask_loc = mask_loc?;

    let mut retval = blast_mask_loc_new(mask_loc.total_size);
    for (copy, locs) in retval.locs_mut().iter_mut().zip(mask_loc.locs()) {
        *copy = blast_seq_loc_list_dup(locs.as_deref());
    }

    Some(retval)
}

/// Given a BlastMaskLoc with an array of lists of DNA mask locations,
/// substitutes that array by a new array of per-protein-frame mask location
/// lists.
/// @param mask_loc Mask locations structure. This structure can have either
/// masks for all frames in nucleotide coordinates (e.g.: the results of
/// translating protein masks to nucleotide) or a single mask per query
/// (i.e.:location NUM_FRAMES*query_index). In the latter case, this mask will
/// be used for all frames. [in|out]
/// @param query_info Query information structure, containing contexts data [in]
/// @note This function does NOT take into consideration the strands requested
/// to be searched, which is INCONSISTENT with what the C++ API does.
pub extern "C-unwind" fn blast_mask_loc_dna_to_protein(
    mask_loc: Option<&mut BlastMaskLoc>,
    query_info: &BlastQueryInfo,
) -> i16 {
    let mut seq_index: u32;

    let Some(mask_loc) = mask_loc else {
        return 0;
    };

    /* Check that the array size in BlastMaskLoc corresponds to the number
    of contexts in BlastQueryInfo. */
    debug_assert!(mask_loc.total_size == query_info.last_context() + 1);

    /* Loop over multiple DNA sequences */
    seq_index = 0;
    while seq_index < query_info.num_queries as u32 {
        let ctx_idx: u32 = NUM_FRAMES as u32 * seq_index;
        let dna_length: i32 =
            blast_query_info_get_query_length(query_info, eBlastTypeBlastx, seq_index as i32);
        let mut context: i32;

        /* Save the DNA masking locations, as they'll be freed and overwritten
         * by their translations */
        let seqlocs = &mut mask_loc.locs_mut()[ctx_idx as usize..];
        let dna_seqlocs: [Option<Box<BlastSeqLoc>>; NUM_FRAMES as usize] =
            core::array::from_fn(|frame| seqlocs[frame].take());

        /* Reproduce this mask for all 6 frames, with translated coordinates */
        context = 0;
        while context < NUM_FRAMES {
            let frame: i16 = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i16;
            let mut prot_tail = &mut seqlocs[context as usize];

            /* If no masks were provided for some frames, use the first one */
            let frame_seqloc = dna_seqlocs[context as usize].as_deref().or(dna_seqlocs[0].as_deref());
            for seq_range in ranges(frame_seqloc) {
                let mut from: i32;
                let mut to: i32;
                /* masks should be 0-offset */
                debug_assert!(seq_range.right < dna_length);
                debug_assert!(seq_range.left >= 0);
                if frame < 0 {
                    from = (dna_length + frame as i32 - seq_range.right) / CODON_LENGTH;
                    to = (dna_length + frame as i32 - seq_range.left) / CODON_LENGTH;
                } else {
                    from = (seq_range.left - frame as i32 + 1) / CODON_LENGTH;
                    to = (seq_range.right - frame as i32 + 1) / CODON_LENGTH;
                }

                if from < 0 {
                    from = 0;
                }
                if to < 0 {
                    to = 0;
                }
                if from >= query_info.contexts()[(ctx_idx + context as u32) as usize].query_length {
                    from =
                        query_info.contexts()[(ctx_idx + context as u32) as usize].query_length - 1;
                }
                if to >= query_info.contexts()[(ctx_idx + context as u32) as usize].query_length {
                    to = query_info.contexts()[(ctx_idx + context as u32) as usize].query_length - 1;
                }

                debug_assert!(from >= 0);
                debug_assert!(to >= 0);
                debug_assert!(
                    from < query_info.contexts()[(ctx_idx + context as u32) as usize].query_length
                );
                debug_assert!(
                    to < query_info.contexts()[(ctx_idx + context as u32) as usize].query_length
                );

                /* Cache the tail of the list to avoid the overhead of
                 * traversing the list when appending to it */
                prot_tail = end_of(prot_tail);
                blast_seq_loc_new(prot_tail, from, to);
            }
            context += 1;
        }
        seq_index += 1;
    }

    0
}

/// Given a BlastMaskLoc with an array of lists of mask locations per protein
/// frame, recalculates all mask offsets in terms of the DNA sequence.
/// @param mask_loc Mask locations structure [in|out]
/// @param query_info Query information structure, containing contexts data [in]
pub extern "C-unwind" fn blast_mask_loc_protein_to_dna(
    mask_loc: Option<&mut BlastMaskLoc>,
    query_info: &BlastQueryInfo,
) -> i16 {
    let status: i16 = 0;
    let mut index: i32;

    /* If there is not mask, there is nothing to convert to DNA coordinates,
    hence just return. */
    let Some(mask_loc) = mask_loc else {
        return 0;
    };

    /* Check that the array size in BlastMaskLoc corresponds to the number
    of contexts in BlastQueryInfo. */
    debug_assert!(mask_loc.total_size == query_info.last_context() + 1);

    /* Loop over all DNA sequences */
    index = 0;
    while index < query_info.num_queries {
        let frame_start: i32 = index * NUM_FRAMES;
        let mut frame_index: i32;
        let dna_length: i32 = blast_query_info_get_query_length(query_info, eBlastTypeBlastx, index);
        /* Loop over all frames of one DNA sequence */
        frame_index = frame_start;
        while frame_index < frame_start + NUM_FRAMES {
            let frame: i16 =
                blast_context_to_frame(eBlastTypeBlastx, (frame_index % NUM_FRAMES) as u32) as i16;
            /* Loop over all mask locations for a given frame */
            for seq_range in ranges_mut(mask_loc.locs_mut()[frame_index as usize].as_deref_mut()) {
                let mut from: i32 = 0;
                let mut to: i32 = 0;
                if frame < 0 {
                    to = dna_length - CODON_LENGTH * seq_range.left + frame as i32;
                    from = dna_length - CODON_LENGTH * seq_range.right + frame as i32 + 1;
                } else {
                    from = CODON_LENGTH * seq_range.left + frame as i32 - 1;
                    to = CODON_LENGTH * seq_range.right + frame as i32 - 1;
                }

                if from < 0 {
                    from = 0;
                }
                if to < 0 {
                    to = 0;
                }
                if from >= dna_length {
                    from = dna_length - 1;
                }
                if to >= dna_length {
                    to = dna_length - 1;
                }

                debug_assert!(from >= 0);
                debug_assert!(to >= 0);
                debug_assert!(from < dna_length);
                debug_assert!(to < dna_length);

                seq_range.left = from;
                seq_range.right = to;
            }
            frame_index += 1;
        }
        index += 1;
    }
    status
}

/// Used for qsort, compares two SeqLoc's by starting position.
pub fn s_seq_range_sort_by_start_position(v1: &Box<BlastSeqLoc>, v2: &Box<BlastSeqLoc>) -> i32 {
    let loc1 = &v1.ssr;
    let loc2 = &v2.ssr;

    if loc1.left < loc2.left {
        return -1;
    } else if loc1.left > loc2.left {
        return 1;
    } else {
        return 0;
    }
}

/// Go through all mask locations in one sequence and combine any that overlap,
/// deallocating the unneeded locations.
/// @param mask_loc The list of masks to be merged (in place) [in|out]
/// @param link_value Largest gap size between locations for which they
///                   should be linked together [in]
pub extern "C-unwind" fn blast_seq_loc_combine(mask_loc: &mut Option<Box<BlastSeqLoc>>, link_value: i32) {
    /* Break up the list into an array of pointers and sort it */
    let mut ptrs = s_blast_seq_loc_list_to_array_of_pointers(mask_loc.take());
    qsort_slice(&mut ptrs, s_seq_range_sort_by_start_position);

    /* Merge the overlapping elements, and rebuild the linked list */
    let mut ptrs = ptrs.into_iter();
    let Some(mut curr_tail) = ptrs.next() else {
        return;
    };
    let mut tail = mask_loc;
    for next in ptrs {
        let stop: i32 = curr_tail.ssr.right;

        if stop + link_value > next.ssr.left {
            curr_tail.ssr.right = MAX(stop, next.ssr.right);
        } else {
            *tail = Some(core::mem::replace(&mut curr_tail, next));
            tail = end_of(tail);
        }
    }
    *tail = Some(curr_tail);
}

/// This function takes the list of mask locations (i.e., regions that
/// should not be searched or not added to lookup table) and makes up a set
/// of SSeqRange*'s in the concatenated sequence built from a set of queries,
/// that should be searched (that is, takes the complement).
/// If all sequences in the query set are completely filtered, then an
/// SSeqRange is created and both of its elements (left and right) are set to
/// -1 to indicate this.
/// If any of the mask_loc's is NULL, an SSeqRange for the full span of the
/// respective query sequence is created.
/// @param program_number Type of BLAST program [in]
/// @param query_info The query information structure [in]
/// @param mask_loc All mask locations [in]
/// @param complement_mask Linked list of SSeqRange*s in the concatenated
///                        sequence to be indexed in the lookup table . [out]
pub extern "C-unwind" fn blast_complement_mask_locations(
    program_number: EBlastProgramType,
    query_info: &BlastQueryInfo,
    mut mask_loc: Option<&mut BlastMaskLoc>,
    complement_mask: &mut Option<Box<BlastSeqLoc>>,
) -> i16 {
    let mut context: i32;
    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;
    /* Pointer to the tail of the complement_mask
    linked list */
    *complement_mask = None;
    let mut tail = complement_mask;

    context = query_info.first_context;
    while context <= query_info.last_context() {
        let mut first: Boolean = TRUE; /* Specifies beginning of query. */
        let mut last_interval_open: Boolean = TRUE; /* if TRUE last interval needs to be closed. */
        let start_offset: i32;
        let end_offset: i32;
        let mut filter_start: i32;
        let mut filter_end: i32;
        let mut left: i32 = 0;
        let mut right: i32; /* Used for left/right extent of a region. */

        if query_info.contexts()[context as usize].is_valid == FALSE {
            context += 1;
            continue;
        }

        start_offset = query_info.contexts()[context as usize].query_offset;
        end_offset = query_info.contexts()[context as usize].query_length + start_offset - 1;
        debug_assert!(start_offset <= end_offset);

        /* mask_loc NULL is simply the case that NULL was passed in, which we
        take to mean that nothing on query is masked. */
        let Some(mask) = mask_loc.as_deref_mut().map(|m| &mut m.locs_mut()[context as usize]).filter(|m| m.is_some()) else {
            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail = end_of(tail);
            blast_seq_loc_new(tail, start_offset, end_offset);
            context += 1;
            continue;
        };

        if blast_is_reverse_strand(k_is_nucl, context) != 0 {
            blast_seq_loc_list_reverse(mask);
        }

        first = TRUE;
        for seq_range in ranges(mask.as_deref()) {
            if blast_is_reverse_strand(k_is_nucl, context) != 0 {
                filter_start = end_offset - seq_range.right;
                filter_end = end_offset - seq_range.left;
            } else {
                filter_start = start_offset + seq_range.left;
                filter_end = start_offset + seq_range.right;
            }
            /* The canonical "state" at the top of this
            while loop is that both "left" and "right" have
            been initialized to their correct values.
            The first time this loop is entered in a call to
            the function this is not true and the following "if"
            statement moves everything to the canonical state. */
            if first != 0 {
                last_interval_open = TRUE;
                first = FALSE;

                if filter_start > start_offset {
                    /* beginning of sequence not filtered */
                    left = start_offset;
                } else {
                    /* beginning of sequence filtered */
                    left = filter_end + 1;
                    continue;
                }
            }

            right = filter_start - 1;

            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail = end_of(tail);
            blast_seq_loc_new(tail, left, right);
            if filter_end >= end_offset {
                /* last masked region at end of sequence */
                last_interval_open = FALSE;
                break;
            } else {
                left = filter_end + 1;
            }
        }

        if last_interval_open != 0 {
            /* Need to finish SSeqRange* for last interval. */
            right = end_offset;
            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail = end_of(tail);
            blast_seq_loc_new(tail, left, right);
        }
        context += 1;
    }
    0
}

/// Runs seg filtering functions, according to the filtering options, returns
/// BlastSeqLoc*. Should combine all SeqLocs so they are non-redundant.
/// @param program_number Type of BLAST program [in]
/// @param sequence The sequence or part of the sequence to be filtered [in]
/// @param length Length of the (sub)sequence [in]
/// @param offset Offset into the full sequence [in]
/// @param filter_options specifies how filtering is to be done [in]
/// @param seqloc_retval Resulting locations for filtered region. [out]
/// @param blast_message error messages on error [out]
/// @return zero on success
pub unsafe fn blast_set_up_filter(
    program_number: EBlastProgramType,
    sequence: *mut u8,
    length: i32,
    offset: i32,
    filter_options: &SBlastFilterOptions,
    seqloc_retval: &mut Option<Box<BlastSeqLoc>>,
    blast_message: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let mut status: i16 = 0; /* return value. */

    *seqloc_retval = None;

    status = s_blast_filter_options_validate(program_number, Some(filter_options), blast_message);
    if status != 0 {
        return status;
    }

    if let Some(seg_options) = &filter_options.seg_options {
        let mut sparamsp = seg_parameters_new_aa();
        sparamsp.overlaps = TRUE;
        if seg_options.window > 0 {
            sparamsp.window = seg_options.window;
        }
        if seg_options.locut > 0.0 {
            sparamsp.locut = seg_options.locut;
        }
        if seg_options.hicut > 0.0 {
            sparamsp.hicut = seg_options.hicut;
        }

        let sequence = core::slice::from_raw_parts(sequence, length.max(0) as usize);
        *seqloc_retval = seq_buffer_seg(sequence, offset, &mut sparamsp).into_list();
    }

    if let Some(read_quality_options) = &filter_options.read_quality_options {
        status = filter_queries_for_mapping(
            sequence,
            length,
            offset,
            read_quality_options,
            seqloc_retval,
        );
    }

    status
}

/// Converts reverse strand coordinates to forward strand in place.
/// @param masks BlastSeqLoc to be reversed [in|out]
/// @param query_length length of query [in]
pub extern "C-unwind" fn blast_seq_loc_reverse(masks: Option<&mut BlastSeqLoc>, query_length: i32) {
    for ssr in ranges_mut(masks) {
        ssr.left = query_length - 1 - ssr.right;
        ssr.right = query_length - 1 - ssr.left;
    }
}

/// Calculates the mask locations one context at a time.
/// @param query_blk sequence [in]
/// @param query_info information about sequences [in]
/// @param context which context is this?  [in]
/// @param program_number program (blastn, blastp, etc.) [in]
/// @param filter_options instructions for producing mask [in]
/// @param filter_out results of filtering operations [out]
/// @param blast_message any error or warning messages [out]
/// @return zero on success
pub unsafe fn s_get_filtering_locations_for_one_context(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
    context: i32,
    program_number: EBlastProgramType,
    filter_options: &SBlastFilterOptions,
    filter_out: &mut Option<Box<BlastSeqLoc>>,
    blast_message: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let mut status: i16 = 0;
    let mut query_length: i32 = 0; /* Length of query described by SeqLocPtr. */
    let context_offset: i32;
    let buffer: *mut u8; /* holds sequence for plus strand or protein. */

    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;

    context_offset = (*query_info).contexts()[context as usize].query_offset;
    buffer = (*query_blk).sequence.offset(context_offset as isize);

    if (*query_info).contexts()[context as usize].is_valid == FALSE {
        return 0;
    }

    query_length = (*query_info).contexts()[context as usize].query_length;

    status = blast_set_up_filter(
        program_number,
        buffer,
        query_length,
        0,
        filter_options,
        filter_out,
        blast_message,
    );
    if status != 0 {
        return status;
    }

    if blast_is_reverse_strand(k_is_nucl, context) == TRUE {
        /* Reverse this as it's on minus strand. */
        blast_seq_loc_reverse(filter_out.as_deref_mut(), query_length);
    }

    /* Extract the mask locations corresponding to this query
    (frame, strand), detach it from other masks.
    NB: for translated search the mask locations are expected in
    protein coordinates. The nucleotide locations must be converted
    to protein coordinates prior to the call to BLAST_MainSetUp.
    */
    {
        /* Auxiliary locations for lower-case masking or any other masking
         * which occurred outside of CORE BLAST */
        let mut lcase_mask_slp = None;
        if let Some(lcase_mask) = (*query_blk).lcase_mask.as_mut()
            && let Some(seqloc_array) = lcase_mask.seqloc_array.as_deref_mut()
        {
            debug_assert!(context < lcase_mask.total_size);
            /* Set location list to NULL, to allow safe memory deallocation,
            ownership transferred to filter_out below. */
            lcase_mask_slp = seqloc_array[context as usize].take();
        }

        /* Attach the lower case mask locations to the filter locations and
        combine them */
        blast_seq_loc_append(filter_out, lcase_mask_slp);
    }

    blast_seq_loc_combine(filter_out, 0);

    0
}

/// Does preparation for filtering and then calls BlastSetUp_Filter
/// @param query_blk sequence to be filtered [in]
/// @param query_info info on sequence to be filtered [in]
/// @param program_number one of blastn,blastp,blastx,etc. [in]
/// @param filter_options specifies how filtering is to be done [in]
/// @param filter_out resulting locations for filtered region. [out]
/// @param blast_message message that needs to be sent back to user.
pub unsafe fn blast_set_up_get_filtering_locations(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
    program_number: EBlastProgramType,
    filter_options: &SBlastFilterOptions,
    filter_maskloc: &mut Option<Box<BlastMaskLoc>>,
    blast_message: &mut Vec<Blast_Message>,
) -> i16 {
    let mut status: i16 = 0;
    let mut context: i32 = 0; /* loop variable. */
    let k_num_contexts: i32 = (*query_info).last_context() + 1;

    debug_assert!(!query_blk.is_null());

    debug_assert!(
        k_num_contexts as u32
            == (*query_info).num_queries as u32 * blast_get_number_of_contexts(program_number)
    );
    let filter_maskloc = filter_maskloc.insert(blast_mask_loc_new(k_num_contexts));

    context = (*query_info).first_context;
    while context <= (*query_info).last_context() {
        let mut filter_per_context: Option<Box<BlastSeqLoc>> = None;
        status = s_get_filtering_locations_for_one_context(
            query_blk,
            query_info,
            context,
            program_number,
            filter_options,
            &mut filter_per_context,
            Some(&mut *blast_message),
        );
        if status != 0 {
            blast_message_write(Some(blast_message), eBlastSevError, context, c"Failure at filtering");
            return status;
        }

        /* NB: for translated searches filter locations are returned in
        protein coordinates, because the DNA lengths of sequences are
        not available here. The caller must take care of converting
        them back to nucleotide coordinates. */
        filter_maskloc.locs_mut()[context as usize] = filter_per_context;
        context += 1;
    }
    0
}

/// Masks the letters in buffer.
/// This is a low-level routine and takes a raw buffer which it assumes
/// to be in ncbistdaa (protein) or blastna (nucleotide).
/// @param buffer the sequence to be masked (will be modified, cannot be NULL or
/// undefined behavior will result).[in|out]
/// @param length length of the sequence to be masked . [in]
/// @param is_na nucleotide if TRUE [in]
/// @param mask_loc the BlastSeqLoc to use for masking [in]
/// @param reverse minus strand if TRUE [in]
/// @param offset how far along sequence is 1st residuse in buffer [in]
pub unsafe extern "C-unwind" fn blast_mask_the_residues(
    buffer: *mut u8,
    length: i32,
    is_na: Boolean,
    mask_loc: Option<&BlastSeqLoc>,
    reverse: Boolean,
    offset: i32,
) {
    let k_masking_letter: u8 = (if is_na != 0 { kNuclMask as i32 } else { kProtMask as i32 }) as u8;
    debug_assert!(!buffer.is_null());
    for ssr in ranges(mask_loc) {
        let mut index: i32;
        let mut start: i32;
        let mut stop: i32;

        if reverse != 0 {
            start = length - 1 - ssr.right;
            stop = length - 1 - ssr.left;
        } else {
            start = ssr.left;
            stop = ssr.right;
        }

        start -= offset;
        stop -= offset;

        debug_assert!(start < length);
        debug_assert!(stop <= length);

        index = start;
        while index <= stop {
            *buffer.offset(index as isize) = k_masking_letter;
            index += 1;
        }
    }
}

/// Mask protein letters that are currently unsupported. This routine
///  is used to make the core ignore letters within protein sequences
///  that cannot (yet) be correctly handled
/// @param seq Protein sequence to be masked (ncbistdaa format required).
///            Letters whose numerical value exceeds a cutoff are
///            converted into kProtMask values [in|out]
/// @param min_invalid The first ncbistdaa value that is considered invalid.
///            All sequence letters with numerical value >= this number
///            are masked [in]
pub unsafe extern "C-unwind" fn blast_mask_unsupported_aa(seq: *mut BLAST_SequenceBlk, min_invalid: u8) {
    let sequence: *mut u8 = (*seq).sequence;
    let length: i32 = (*seq).length;
    let mut i: i32;

    i = 0;
    while i < length {
        if *sequence.offset(i as isize) >= min_invalid {
            *sequence.offset(i as isize) = kProtMask;
        }
        i += 1;
    }
}

/// Masks the sequence given a BlastMaskLoc
/// @param query_blk sequence to be filtered [in]
/// @param query_info info on sequence to be filtered [in]
/// @param filter_maskloc Locations to filter [in]
/// @param program_number one of blastn,blastp,blastx,etc. [in]
pub unsafe extern "C-unwind" fn blast_set_up_mask_query(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
    filter_maskloc: &BlastMaskLoc,
    program_number: EBlastProgramType,
) {
    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;
    let mut context: i32; /* loop variable. */
    let total_length: i32;

    debug_assert!(!query_blk.is_null());

    /* Check for whether filter_maskloc is empty. */
    if filter_maskloc.locs().iter().all(|loc| loc.is_none()) {
        return;
    }

    total_length = (*query_info).contexts()[(*query_info).last_context() as usize].query_offset
        + (*query_info).contexts()[(*query_info).last_context() as usize].query_length
        + 2;
    (*query_blk).sequence_start_nomask =
        blast_mem_dup((*query_blk).sequence_start.cast(), total_length as usize).cast();
    (*query_blk).sequence_nomask = (*query_blk).sequence_start_nomask.add(1);
    (*query_blk).nomask_allocated = TRUE;

    context = (*query_info).first_context;
    while context <= (*query_info).last_context() {
        let mut query_length: i32 = 0;
        let mut context_offset: i32 = 0;
        let mut buffer: *mut u8 = null_mut(); /* holds sequence */

        if (*query_info).contexts()[context as usize].is_valid == FALSE {
            context += 1;
            continue;
        }

        query_length = (*query_info).contexts()[context as usize].query_length;

        context_offset = (*query_info).contexts()[context as usize].query_offset;
        buffer = (*query_blk).sequence.offset(context_offset as isize);
        debug_assert!(!buffer.is_null());

        blast_mask_the_residues(
            buffer,
            query_length,
            k_is_nucl,
            filter_maskloc.locs()[context as usize].as_deref(),
            blast_is_reverse_strand(k_is_nucl, context),
            0,
        );
        context += 1;
    }
}

/// For making a list of `BlastSeqLoc`
#[derive(Default)]
pub struct CBlastSeqLoc(Vec<SSeqRange>);

impl CBlastSeqLoc {
    pub fn from_list(list: Option<Box<BlastSeqLoc>>) -> Self {
        CBlastSeqLoc(ranges(list.as_deref()).copied().collect())
    }

    /// For functions of the core
    pub fn into_list(self) -> Option<Box<BlastSeqLoc>> {
        let mut list = None;
        for range in self.0.into_iter().rev() {
            let mut loc = BlastSeqLoc::new(range.left, range.right);
            loc.next = list;
            list = Some(loc);
        }
        list
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// `BlastSeqLocNew()`
    pub fn push(&mut self, left: i32, right: i32) {
        self.0.push(SSeqRange { left, right });
    }

    /// `BlastSeqLocAppend()`
    pub fn append(&mut self, other: CBlastSeqLoc) {
        self.0.extend(other.0);
    }

    pub fn iter(&self) -> impl Iterator<Item = &SSeqRange> {
        self.0.iter()
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut SSeqRange> {
        self.0.iter_mut()
    }

    /// `BlastSeqLocCombine()`
    pub fn combine(&mut self, link_value: i32) {
        let mut list = core::mem::take(self).into_list();
        blast_seq_loc_combine(&mut list, link_value);
        *self = Self::from_list(list);
    }

    /// `BlastSeqLoc_RestrictToInterval()`
    pub fn restrict_to_interval(&mut self, from: i32, to: i32) {
        let mut list = core::mem::take(self).into_list();
        blast_seq_loc_restrict_to_interval(&mut list, from, to);
        *self = Self::from_list(list);
    }
}
