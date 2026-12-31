//! Port of `include/algo/blast/core/blast_filter.h` and `src/algo/blast/core/blast_filter.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long, c_void};
use core::ptr::null_mut;
use libc::{atoi, calloc, memcpy, memset, qsort, realloc, snprintf, sscanf, strcasecmp, strcat, strdup, strlen, strstr};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastMaskLoc, BlastSeqLoc, CODON_LENGTH, NUM_FRAMES, SSeqRange, sfree};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevError, kBlastMessageNoContext};
use crate::algo::blast::core::blast_options::{SBlastFilterOptions, SDustOptions, SRepeatFilterOptions, SSegOptions, SWindowMaskerOptions, eEmpty, kDustLevel, kDustLinker, kDustWindow, s_blast_filter_options_mask_at_hash, s_blast_filter_options_new, s_blast_filter_options_validate, s_dust_options_free, s_dust_options_new, s_repeat_filter_options_free, s_repeat_filter_options_new, s_seg_options_free, s_seg_options_new, s_window_masker_options_free, s_window_masker_options_new};
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeMapping};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_get_query_length};
use crate::algo::blast::core::blast_setup::blast_seq_loc_restrict_to_interval;
use crate::algo::blast::core::blast_seg::{kSegHicut, kSegLocut, kSegWindow, seg_parameters_new_aa, seq_buffer_seg};
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_number_of_contexts};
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
pub unsafe extern "C-unwind" fn s_parse_repeat_options(
    repeat_options: *const c_char,
    dbname: *mut *mut c_char,
) -> i16 {
    let mut ptr: *mut c_char;

    debug_assert!(!dbname.is_null());
    *dbname = null_mut();

    if repeat_options.is_null() {
        return 0;
    }

    ptr = strstr(repeat_options, c"-d".as_ptr());
    if !ptr.is_null() {
        ptr = ptr.add(2);
        while *ptr == b' ' as c_char || *ptr == b'\t' as c_char {
            ptr = ptr.add(1);
        }
        *dbname = strdup(ptr);
    }
    0
}

/// Parses window masker options string.
/// @param winmask_options Input character string [in]
/// @param dbname Database name for window masker filtering [out]
/// @param taxid Taxonomic ID for window masker filtering [out]
pub unsafe extern "C-unwind" fn s_parse_window_masker_options(
    winmask_options: *const c_char,
    dbname: *mut *mut c_char,
    taxid: *mut i32,
) -> i16 {
    let mut ptr: *mut c_char = null_mut();

    debug_assert!(!dbname.is_null());
    *dbname = null_mut();

    if winmask_options.is_null() {
        return 0;
    }

    ptr = strstr(winmask_options, c"-d".as_ptr());

    if !ptr.is_null() {
        let mut endp: *mut c_char = null_mut();

        ptr = ptr.add(2);
        while *ptr == b' ' as c_char || *ptr == b'\t' as c_char {
            ptr = ptr.add(1);
        }

        *dbname = strdup(ptr);

        endp = *dbname;
        while *endp != 0 {
            if *endp == b' ' as c_char || *endp == b'\t' as c_char {
                *endp = 0;
                break;
            }
            endp = endp.add(1);
        }
    } else {
        ptr = strstr(winmask_options, c"-t".as_ptr());

        if !ptr.is_null() {
            ptr = ptr.add(2);
            while *ptr == b' ' as c_char || *ptr == b'\t' as c_char {
                ptr = ptr.add(1);
            }
            *taxid = atoi(ptr);
        }
    }

    0
}

/// Parses options used for dust.
/// @param ptr buffer containing instructions. [in]
/// @param level sets level for dust. [out]
/// @param window sets window for dust [out]
/// @param linker sets linker for dust. [out]
pub unsafe extern "C-unwind" fn s_parse_dust_options(
    mut ptr: *const c_char,
    level: *mut i32,
    window: *mut i32,
    linker: *mut i32,
) -> i16 {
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
        if *ptr == b' ' as c_char || *ptr == NULLB {
            let mut tmplong: c_long = 0;
            buffer[index1 as usize] = NULLB;
            index1 = 0;
            match arg {
                0 => {
                    sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong);
                    level_pri = tmplong as i32;
                }
                1 => {
                    sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong);
                    window_pri = tmplong as i32;
                }
                2 => {
                    sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong);
                    linker_pri = tmplong as i32;
                }
                _ => {}
            }

            arg += 1;
            while *ptr == b' ' as c_char {
                ptr = ptr.add(1);
            }

            /* end of the buffer. */
            if *ptr == NULLB {
                break;
            }
        } else {
            buffer[index1 as usize] = *ptr;
            ptr = ptr.add(1);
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
pub unsafe extern "C-unwind" fn s_parse_seg_options(
    mut ptr: *const c_char,
    window: *mut i32,
    locut: *mut f64,
    hicut: *mut f64,
) -> i16 {
    let mut buffer: [c_char; BLASTOPTIONS_BUFFER_SIZE as usize] = [0; BLASTOPTIONS_BUFFER_SIZE as usize];
    let mut arg: i32;
    let mut index: i32;
    let mut index1: i32;

    arg = 0;
    index1 = 0;
    index = 0;
    while index < BLASTOPTIONS_BUFFER_SIZE {
        if *ptr == b' ' as c_char || *ptr == NULLB {
            let mut tmplong: c_long = 0;
            let mut tmpdouble: f64 = 0.0;
            buffer[index1 as usize] = NULLB;
            index1 = 0;
            match arg {
                0 => {
                    sscanf(buffer.as_mut_ptr(), c"%ld".as_ptr(), &raw mut tmplong);
                    *window = tmplong as i32;
                }
                1 => {
                    sscanf(buffer.as_mut_ptr(), c"%le".as_ptr(), &raw mut tmpdouble);
                    *locut = tmpdouble;
                }
                2 => {
                    sscanf(buffer.as_mut_ptr(), c"%le".as_ptr(), &raw mut tmpdouble);
                    *hicut = tmpdouble;
                }
                _ => {}
            }

            arg += 1;
            while *ptr == b' ' as c_char {
                ptr = ptr.add(1);
            }

            /* end of the buffer. */
            if *ptr == NULLB {
                break;
            }
        } else {
            buffer[index1 as usize] = *ptr;
            ptr = ptr.add(1);
            index1 += 1;
        }
        index += 1;
    }
    if arg != 0 && arg != 3 {
        return 1;
    }

    0
}

pub unsafe extern "C-unwind" fn s_safe_str_cat(
    dest: *mut *mut c_char,
    dest_size: *mut u32,
    string2append: *const c_char,
) -> *mut c_char {
    let dest_length: usize = strlen(*dest);
    let string2append_length: usize = strlen(string2append);
    if dest_length + string2append_length + 1 > *dest_size as usize {
        let target_size: usize = MAX(string2append_length, dest_length) * 2;
        *dest = realloc((*dest).cast(), target_size).cast();
        if !(*dest).is_null() {
            *dest_size = target_size as u32;
        } else {
            sfree!(*dest);
            return null_mut();
        }
    }
    strcat(*dest, string2append);
    *dest
}

pub unsafe extern "C-unwind" fn blast_filtering_options_to_string(
    filtering_options: *const SBlastFilterOptions,
) -> *mut c_char {
    let mut retval: *mut c_char = null_mut();
    let mut retval_size: u32 = 0;

    if filtering_options.is_null() {
        return strdup(c"F".as_ptr());
    }

    retval_size = 64; /* Usually this will suffice */
    retval = calloc(retval_size as usize, size_of::<c_char>()).cast();

    if !(*filtering_options).dust_options.is_null() {
        if (*(*filtering_options).dust_options).level == kDustLevel
            && (*(*filtering_options).dust_options).window == kDustWindow
            && (*(*filtering_options).dust_options).linker == kDustLinker
        {
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"L;".as_ptr()).is_null() {
                return null_mut();
            }
        } else {
            let mut buffer: [c_char; 24] =
                [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"D %d %d %d;".as_ptr(),
                (*(*filtering_options).dust_options).level,
                (*(*filtering_options).dust_options).window,
                (*(*filtering_options).dust_options).linker,
            );
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, buffer.as_mut_ptr()).is_null() {
                return null_mut();
            }
        }
    }

    if !(*filtering_options).seg_options.is_null() {
        if (*(*filtering_options).seg_options).window == kSegWindow
            && (*(*filtering_options).seg_options).locut == kSegLocut
            && (*(*filtering_options).seg_options).hicut == kSegHicut
        {
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"L;".as_ptr()).is_null() {
                return null_mut();
            }
        } else {
            let mut buffer: [c_char; 24] =
                [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"S %d %1.1f %1.1f;".as_ptr(),
                (*(*filtering_options).seg_options).window,
                (*(*filtering_options).seg_options).locut,
                (*(*filtering_options).seg_options).hicut,
            );
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, buffer.as_mut_ptr()).is_null() {
                return null_mut();
            }
        }
    }

    if !(*filtering_options).repeat_filter_options.is_null() {
        if !(*(*filtering_options).repeat_filter_options).database.is_null() {
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"R -d ".as_ptr()).is_null() {
                return null_mut();
            }
            if s_safe_str_cat(
                &raw mut retval,
                &raw mut retval_size,
                (*(*filtering_options).repeat_filter_options).database,
            )
            .is_null()
            {
                return null_mut();
            }
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c";".as_ptr()).is_null() {
                return null_mut();
            }
        } else {
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"R;".as_ptr()).is_null() {
                return null_mut();
            }
        }
    }

    if !(*filtering_options).window_masker_options.is_null() {
        if (*(*filtering_options).window_masker_options).taxid != 0 {
            let mut buffer: [c_char; 24] =
                [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"W -t %d;".as_ptr(),
                (*(*filtering_options).window_masker_options).taxid,
            );
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, buffer.as_mut_ptr()).is_null() {
                return null_mut();
            }
        } else if !(*(*filtering_options).window_masker_options).database.is_null() {
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"W -d ".as_ptr()).is_null() {
                return null_mut();
            }
            if s_safe_str_cat(
                &raw mut retval,
                &raw mut retval_size,
                (*(*filtering_options).window_masker_options).database,
            )
            .is_null()
            {
                return null_mut();
            }
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c";".as_ptr()).is_null() {
                return null_mut();
            }
        }
    }

    /* Mask at hash is a modifier for other filtering options, as such it
     * doesn't make sense to apply it by itself */
    if s_blast_filter_options_mask_at_hash(filtering_options) != 0 {
        if strlen(retval) != 0 {
            /* Add mask at hash as a modifier for other filtering options */
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"m;".as_ptr()).is_null() {
                return null_mut();
            }
        } else {
            /* We still need to set "m" in a filter string (WB-391, WB-394) */
            /* The string below can be modified into "mF" or "mL" or
            whatever is decided to be the conventional meaning */
            if s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"m;".as_ptr()).is_null() {
                return null_mut();
            }
        }
    }

    if strlen(retval) == 0 {
        s_safe_str_cat(&raw mut retval, &raw mut retval_size, c"F".as_ptr())
    } else {
        retval
    }
}

/// Produces SBlastFilterOptions from a string that has been traditionally supported
/// in blast.
/// @param program_number Type of BLAST program [in]
/// @param instructions the string describing the filtering to be done [in]
/// @param filtering_options the structure to be filled in [out]
/// @param blast_message optional field for error messages [out]
/// @return zero on success
pub unsafe extern "C-unwind" fn blast_filtering_options_from_string(
    program_number: EBlastProgramType,
    instructions: *const c_char,
    filtering_options: *mut *mut SBlastFilterOptions,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut mask_at_hash: Boolean = FALSE; /* the default. */
    let mut buffer: *mut c_char;
    let mut ptr: *const c_char = instructions;
    let mut error_buffer: [c_char; 1024] = [0; 1024];
    let mut status: i16 = 0;
    let mut seg_options: *mut SSegOptions = null_mut();
    let mut dust_options: *mut SDustOptions = null_mut();
    let mut repeat_options: *mut SRepeatFilterOptions = null_mut();
    let mut winmask_options: *mut SWindowMaskerOptions = null_mut();

    *filtering_options = null_mut();
    if !blast_message.is_null() {
        *blast_message = null_mut();
    }

    if instructions.is_null() || strcasecmp(instructions, c"F".as_ptr()) == 0 {
        s_blast_filter_options_new(filtering_options, eEmpty);
        return status;
    }

    buffer = calloc(strlen(instructions), size_of::<c_char>()).cast();
    /* allow old-style filters when m cannot be followed by the ';' */
    if *ptr.add(0) == b'm' as c_char && *ptr.add(1) == b' ' as c_char {
        mask_at_hash = TRUE;
        ptr = ptr.add(2);
    }

    while *ptr != NULLB {
        if *ptr == b'S' as c_char {
            s_seg_options_new(&raw mut seg_options);
            ptr = s_load_options_to_buffer(ptr.add(1), buffer);
            if *buffer.add(0) != NULLB {
                let mut window: i32 = 0;
                let mut locut: f64 = 0.0;
                let mut hicut: f64 = 0.0;
                status = s_parse_seg_options(buffer, &raw mut window, &raw mut locut, &raw mut hicut);
                if status != 0 {
                    seg_options = s_seg_options_free(seg_options);
                    snprintf(
                        error_buffer.as_mut_ptr(),
                        size_of_val(&error_buffer),
                        c"Error parsing filter string: %s".as_ptr(),
                        buffer,
                    );
                    if !blast_message.is_null() {
                        blast_message_write(
                            blast_message,
                            eBlastSevError,
                            kBlastMessageNoContext,
                            error_buffer.as_mut_ptr(),
                        );
                    }
                    sfree!(buffer);
                    return status;
                }
                (*seg_options).window = window;
                (*seg_options).locut = locut;
                (*seg_options).hicut = hicut;
            }
        } else if *ptr == b'D' as c_char {
            s_dust_options_new(&raw mut dust_options);
            ptr = s_load_options_to_buffer(ptr.add(1), buffer);
            if *buffer.add(0) != NULLB {
                let mut window: i32 = 0;
                let mut level: i32 = 0;
                let mut linker: i32 = 0;
                status = s_parse_dust_options(buffer, &raw mut level, &raw mut window, &raw mut linker);
                if status != 0 {
                    dust_options = s_dust_options_free(dust_options);
                    snprintf(
                        error_buffer.as_mut_ptr(),
                        size_of_val(&error_buffer),
                        c"Error parsing filter string: %s".as_ptr(),
                        buffer,
                    );
                    if !blast_message.is_null() {
                        blast_message_write(
                            blast_message,
                            eBlastSevError,
                            kBlastMessageNoContext,
                            error_buffer.as_mut_ptr(),
                        );
                    }
                    sfree!(buffer);
                    return status;
                }
                (*dust_options).level = level;
                (*dust_options).window = window;
                (*dust_options).linker = linker;
            }
        } else if *ptr == b'R' as c_char {
            s_repeat_filter_options_new(&raw mut repeat_options);
            ptr = s_load_options_to_buffer(ptr.add(1), buffer);
            if *buffer.add(0) != NULLB {
                let mut dbname: *mut c_char = null_mut();
                status = s_parse_repeat_options(buffer, &raw mut dbname);
                if status != 0 {
                    repeat_options = s_repeat_filter_options_free(repeat_options);
                    snprintf(
                        error_buffer.as_mut_ptr(),
                        size_of_val(&error_buffer),
                        c"Error parsing filter string: %s".as_ptr(),
                        buffer,
                    );
                    if !blast_message.is_null() {
                        blast_message_write(
                            blast_message,
                            eBlastSevError,
                            kBlastMessageNoContext,
                            error_buffer.as_mut_ptr(),
                        );
                    }
                    sfree!(buffer);
                    return status;
                }
                if !dbname.is_null() {
                    sfree!((*repeat_options).database);
                    (*repeat_options).database = dbname;
                }
            }
        } else if *ptr == b'W' as c_char {
            s_window_masker_options_new(&raw mut winmask_options);

            ptr = s_load_options_to_buffer(ptr.add(1), buffer);
            if *buffer.add(0) != NULLB {
                let mut dbname: *mut c_char = null_mut();
                let mut taxid: i32 = 0;

                status = s_parse_window_masker_options(buffer, &raw mut dbname, &raw mut taxid);
                if status != 0 {
                    winmask_options = s_window_masker_options_free(winmask_options);
                    snprintf(
                        error_buffer.as_mut_ptr(),
                        size_of_val(&error_buffer),
                        c"Error parsing filter string: %s".as_ptr(),
                        buffer,
                    );
                    if !blast_message.is_null() {
                        blast_message_write(
                            blast_message,
                            eBlastSevError,
                            kBlastMessageNoContext,
                            error_buffer.as_mut_ptr(),
                        );
                    }

                    sfree!(buffer);
                    return status;
                }
                if !dbname.is_null() {
                    sfree!((*winmask_options).database);
                    (*winmask_options).database = dbname;
                }
                if taxid != 0 {
                    (*winmask_options).taxid = taxid;
                }
            }
        } else if *ptr == b'L' as c_char || *ptr == b'T' as c_char {
            /* do low-complexity filtering; dust for blastn, otherwise seg.*/
            if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
                s_dust_options_new(&raw mut dust_options);
            } else {
                s_seg_options_new(&raw mut seg_options);
            }
            ptr = ptr.add(1);
        } else if *ptr == b'm' as c_char {
            mask_at_hash = TRUE;
            ptr = ptr.add(1);
        } else {
            /* Nothing applied */
            ptr = ptr.add(1);
        }
    }
    sfree!(buffer);

    status = s_blast_filter_options_new(filtering_options, eEmpty);
    if status != 0 {
        return status;
    }

    (**filtering_options).dust_options = dust_options;
    (**filtering_options).seg_options = seg_options;
    (**filtering_options).repeat_filter_options = repeat_options;
    (**filtering_options).window_masker_options = winmask_options;
    (**filtering_options).mask_at_hash = mask_at_hash;

    status
}

pub unsafe extern "C-unwind" fn blast_seq_loc_new(
    head: *mut *mut BlastSeqLoc,
    from: i32,
    to: i32,
) -> *mut BlastSeqLoc {
    let loc: *mut BlastSeqLoc = calloc(1, size_of::<BlastSeqLoc>()).cast();
    if loc.is_null() {
        return null_mut();
    }
    (*loc).ssr = calloc(1, size_of::<SSeqRange>()).cast();
    (*(*loc).ssr).left = from;
    (*(*loc).ssr).right = to;

    blast_seq_loc_append(head, loc)
}

pub unsafe extern "C-unwind" fn blast_seq_loc_append(
    head: *mut *mut BlastSeqLoc,
    node: *mut BlastSeqLoc,
) -> *mut BlastSeqLoc {
    if node.is_null() {
        return null_mut();
    }

    if !head.is_null() {
        if !(*head).is_null() {
            let mut tmp: *mut BlastSeqLoc = *head;
            while !(*tmp).next.is_null() {
                tmp = (*tmp).next;
            }
            (*tmp).next = node;
        } else {
            *head = node;
        }
    }

    node
}

/// Makes a copy of the BlastSeqLoc and also a copy of the
/// SSRange element.  Does not copy BlastSeqLoc that is pointed
/// to by "next".
/// @param source the object to be copied [in]
/// @return another BlastSeqLoc*
pub unsafe extern "C-unwind" fn s_blast_seq_loc_node_dup(source: *mut BlastSeqLoc) -> *mut BlastSeqLoc {
    if source.is_null() {
        return null_mut();
    }
    debug_assert!(!(*source).ssr.is_null());
    blast_seq_loc_new(null_mut(), (*(*source).ssr).left, (*(*source).ssr).right)
}

/// Calculates number of links in a chain of BlastSeqLoc's.
/// @param var Chain of BlastSeqLoc structures [in]
/// @return Number of links in the chain.
pub unsafe extern "C-unwind" fn s_blast_seq_loc_len(var: *const BlastSeqLoc) -> i32 {
    let mut itr: *mut BlastSeqLoc = null_mut();
    let mut retval: i32 = 0;

    itr = var.cast_mut();
    while !itr.is_null() {
        itr = (*itr).next;
        retval += 1;
    }
    retval
}

/// Converts a BlastSeqLoc list to an array of pointers, each pointing to an
/// element of the list passed in to this function and the last element points
/// to NULL
/// @param list List to convert to an array of pointers [in]
/// @param count number of elements populated in the array [out]
pub unsafe extern "C-unwind" fn s_blast_seq_loc_list_to_array_of_pointers(
    list: *const BlastSeqLoc,
    count: *mut i32,
) -> *mut *mut BlastSeqLoc {
    let mut tmp: *mut BlastSeqLoc;
    let retval: *mut *mut BlastSeqLoc;
    let mut i: i32;
    *count = 0;

    if list.is_null() {
        return null_mut();
    }

    *count = s_blast_seq_loc_len(list);
    retval = calloc(*count as usize + 1, size_of::<*mut BlastSeqLoc>()).cast();
    tmp = list.cast_mut();
    i = 0;
    while !tmp.is_null() && i < *count {
        *retval.offset(i as isize) = tmp;
        tmp = (*tmp).next;
        i += 1;
    }
    retval
}

/// Reverse elements in the list
/// @param head pointer to pointer to the head of the list. [in|out]
/// (this is not declared static so that it can be tested in the unit tests
pub unsafe extern "C-unwind" fn blast_seq_loc_list_reverse(head: *mut *mut BlastSeqLoc) {
    let mut ptrs: *mut *mut BlastSeqLoc = null_mut(); /* array of pointers to BlastSeqLoc elements */
    let mut num_elems: i32 = 0;
    let mut i: i32 = 0;

    if head.is_null() {
        return;
    }

    ptrs = s_blast_seq_loc_list_to_array_of_pointers(*head, &raw mut num_elems);
    if num_elems == 0 {
        return;
    }
    debug_assert!(!ptrs.is_null());
    *head = *ptrs.offset((num_elems - 1) as isize);
    i = num_elems - 1;
    while i > 0 {
        (**ptrs.offset(i as isize)).next = *ptrs.offset((i - 1) as isize);
        i -= 1;
    }
    (**ptrs.add(0)).next = null_mut();
    sfree!(ptrs);
}

pub unsafe extern "C-unwind" fn blast_seq_loc_node_free(mut loc: *mut BlastSeqLoc) -> *mut BlastSeqLoc {
    if loc.is_null() {
        return null_mut();
    }
    sfree!((*loc).ssr);
    sfree!(loc);
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_seq_loc_free(mut loc: *mut BlastSeqLoc) -> *mut BlastSeqLoc {
    while !loc.is_null() {
        let next_loc: *mut BlastSeqLoc = (*loc).next;
        loc = blast_seq_loc_node_free(loc);
        loc = next_loc;
    }
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_seq_loc_list_dup(mut head: *mut BlastSeqLoc) -> *mut BlastSeqLoc {
    let mut retval: *mut BlastSeqLoc = null_mut();
    let mut retval_tail: *mut BlastSeqLoc = null_mut();

    while !head.is_null() {
        retval_tail = blast_seq_loc_append(
            if !retval_tail.is_null() { &raw mut retval_tail } else { &raw mut retval },
            s_blast_seq_loc_node_dup(head),
        );
        head = (*head).next;
    }

    retval
}

pub unsafe extern "C-unwind" fn blast_mask_loc_new(total: i32) -> *mut BlastMaskLoc {
    let retval: *mut BlastMaskLoc = calloc(1, size_of::<BlastMaskLoc>()).cast();
    (*retval).total_size = total;
    if total > 0 {
        (*retval).seqloc_array = calloc(total as usize, size_of::<*mut BlastSeqLoc>()).cast();
    }
    retval
}

pub unsafe extern "C-unwind" fn blast_mask_loc_dup(mask_loc: *const BlastMaskLoc) -> *mut BlastMaskLoc {
    let mut retval: *mut BlastMaskLoc = null_mut();
    let mut index: i32 = 0;

    if mask_loc.is_null() {
        return null_mut();
    }

    retval = blast_mask_loc_new((*mask_loc).total_size);

    index = 0;
    while index < (*mask_loc).total_size {
        *(*retval).seqloc_array.offset(index as isize) =
            blast_seq_loc_list_dup(*(*mask_loc).seqloc_array.offset(index as isize));
        index += 1;
    }

    retval
}

pub unsafe extern "C-unwind" fn blast_mask_loc_free(mut mask_loc: *mut BlastMaskLoc) -> *mut BlastMaskLoc {
    let mut index: i32;

    if mask_loc.is_null() {
        return null_mut();
    }

    index = 0;
    while index < (*mask_loc).total_size {
        if !(*mask_loc).seqloc_array.is_null() {
            blast_seq_loc_free(*(*mask_loc).seqloc_array.offset(index as isize));
        }
        index += 1;
    }
    sfree!((*mask_loc).seqloc_array);
    sfree!(mask_loc);
    null_mut()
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
pub unsafe extern "C-unwind" fn blast_mask_loc_dna_to_protein(
    mask_loc: *mut BlastMaskLoc,
    query_info: *const BlastQueryInfo,
) -> i16 {
    let mut seq_index: u32;
    let mut dna_seqlocs: [*mut BlastSeqLoc; NUM_FRAMES as usize] = core::mem::zeroed();

    if mask_loc.is_null() {
        return 0;
    }

    /* Check that the array size in BlastMaskLoc corresponds to the number
    of contexts in BlastQueryInfo. */
    debug_assert!((*mask_loc).total_size == (*query_info).last_context + 1);

    /* Loop over multiple DNA sequences */
    seq_index = 0;
    while seq_index < (*query_info).num_queries as u32 {
        let ctx_idx: u32 = NUM_FRAMES as u32 * seq_index;
        let dna_length: i32 =
            blast_query_info_get_query_length(query_info, eBlastTypeBlastx, seq_index as i32);
        let mut context: i32;

        /* Save the DNA masking locations, as they'll be freed and overwritten
         * by their translations */
        memset((&raw mut dna_seqlocs).cast(), 0, size_of_val(&dna_seqlocs));
        memcpy(
            (&raw mut dna_seqlocs).cast(),
            (*mask_loc).seqloc_array.add(ctx_idx as usize).cast(),
            size_of_val(&dna_seqlocs),
        );
        memset((*mask_loc).seqloc_array.add(ctx_idx as usize).cast(), 0, size_of_val(&dna_seqlocs));

        /* Reproduce this mask for all 6 frames, with translated coordinates */
        context = 0;
        while context < NUM_FRAMES {
            let frame: i16 = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i16;
            let mut frame_seqloc: *mut BlastSeqLoc = dna_seqlocs[context as usize];
            let mut prot_tail: *mut BlastSeqLoc = null_mut();
            let mut itr: *mut BlastSeqLoc = null_mut();

            /* If no masks were provided for some frames, use the first one */
            if frame_seqloc.is_null() && !dna_seqlocs[0].is_null() {
                frame_seqloc = dna_seqlocs[0];
            }
            itr = frame_seqloc;
            while !itr.is_null() {
                let mut from: i32;
                let mut to: i32;
                let seq_range: *mut SSeqRange = (*itr).ssr;
                /* masks should be 0-offset */
                debug_assert!((*seq_range).right < dna_length);
                debug_assert!((*seq_range).left >= 0);
                if frame < 0 {
                    from = (dna_length + frame as i32 - (*seq_range).right) / CODON_LENGTH;
                    to = (dna_length + frame as i32 - (*seq_range).left) / CODON_LENGTH;
                } else {
                    from = ((*seq_range).left - frame as i32 + 1) / CODON_LENGTH;
                    to = ((*seq_range).right - frame as i32 + 1) / CODON_LENGTH;
                }

                if from < 0 {
                    from = 0;
                }
                if to < 0 {
                    to = 0;
                }
                if from >= (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length {
                    from =
                        (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length - 1;
                }
                if to >= (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length {
                    to = (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length - 1;
                }

                debug_assert!(from >= 0);
                debug_assert!(to >= 0);
                debug_assert!(
                    from < (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length
                );
                debug_assert!(
                    to < (*(*query_info).contexts.add((ctx_idx + context as u32) as usize)).query_length
                );

                /* Cache the tail of the list to avoid the overhead of
                 * traversing the list when appending to it */
                prot_tail = blast_seq_loc_new(
                    if !prot_tail.is_null() {
                        &raw mut prot_tail
                    } else {
                        (*mask_loc).seqloc_array.add((ctx_idx + context as u32) as usize)
                    },
                    from,
                    to,
                );
                itr = (*itr).next;
            }
            context += 1;
        }
        context = 0;
        while context < NUM_FRAMES {
            blast_seq_loc_free(dna_seqlocs[context as usize]);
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
pub unsafe extern "C-unwind" fn blast_mask_loc_protein_to_dna(
    mask_loc: *mut BlastMaskLoc,
    query_info: *const BlastQueryInfo,
) -> i16 {
    let status: i16 = 0;
    let mut index: i32;

    /* If there is not mask, there is nothing to convert to DNA coordinates,
    hence just return. */
    if mask_loc.is_null() {
        return 0;
    }

    /* Check that the array size in BlastMaskLoc corresponds to the number
    of contexts in BlastQueryInfo. */
    debug_assert!((*mask_loc).total_size == (*query_info).last_context + 1);

    /* Loop over all DNA sequences */
    index = 0;
    while index < (*query_info).num_queries {
        let frame_start: i32 = index * NUM_FRAMES;
        let mut frame_index: i32;
        let dna_length: i32 = blast_query_info_get_query_length(query_info, eBlastTypeBlastx, index);
        /* Loop over all frames of one DNA sequence */
        frame_index = frame_start;
        while frame_index < frame_start + NUM_FRAMES {
            let mut loc: *mut BlastSeqLoc;
            let frame: i16 =
                blast_context_to_frame(eBlastTypeBlastx, (frame_index % NUM_FRAMES) as u32) as i16;
            /* Loop over all mask locations for a given frame */
            loc = *(*mask_loc).seqloc_array.offset(frame_index as isize);
            while !loc.is_null() {
                let mut from: i32 = 0;
                let mut to: i32 = 0;
                let seq_range: *mut SSeqRange = (*loc).ssr;
                if frame < 0 {
                    to = dna_length - CODON_LENGTH * (*seq_range).left + frame as i32;
                    from = dna_length - CODON_LENGTH * (*seq_range).right + frame as i32 + 1;
                } else {
                    from = CODON_LENGTH * (*seq_range).left + frame as i32 - 1;
                    to = CODON_LENGTH * (*seq_range).right + frame as i32 - 1;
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

                (*seq_range).left = from;
                (*seq_range).right = to;
                loc = (*loc).next;
            }
            frame_index += 1;
        }
        index += 1;
    }
    status
}

/// Used for qsort, compares two SeqLoc's by starting position.
pub unsafe extern "C" fn s_seq_range_sort_by_start_position(vp1: *const c_void, vp2: *const c_void) -> i32 {
    let v1: *mut BlastSeqLoc = *vp1.cast_mut().cast();
    let v2: *mut BlastSeqLoc = *vp2.cast_mut().cast();
    let loc1: *mut SSeqRange = (*v1).ssr;
    let loc2: *mut SSeqRange = (*v2).ssr;

    if (*loc1).left < (*loc2).left {
        return -1;
    } else if (*loc1).left > (*loc2).left {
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
pub unsafe extern "C-unwind" fn blast_seq_loc_combine(mask_loc: *mut *mut BlastSeqLoc, link_value: i32) {
    let mut ptrs: *mut *mut BlastSeqLoc = null_mut();
    let mut i: i32 = 0;
    let mut num_elems: i32 = 0;

    /* Break up the list into an array of pointers and sort it */
    ptrs = s_blast_seq_loc_list_to_array_of_pointers(*mask_loc, &raw mut num_elems);
    if num_elems == 0 {
        return;
    }
    debug_assert!(!ptrs.is_null());
    qsort(
        ptrs.cast(),
        num_elems as usize,
        size_of::<*mut BlastSeqLoc>(),
        Some(s_seq_range_sort_by_start_position),
    );

    /* Merge the overlapping elements */
    {
        *mask_loc = *ptrs.add(0);
        let mut curr_tail: *mut BlastSeqLoc = *mask_loc;
        i = 0;
        while i < num_elems - 1 {
            let next_ssr: *const SSeqRange = (**ptrs.offset((i + 1) as isize)).ssr;
            let stop: i32 = (*(*curr_tail).ssr).right;

            if stop + link_value > (*next_ssr).left {
                (*(*curr_tail).ssr).right = MAX(stop, (*next_ssr).right);
                *ptrs.offset((i + 1) as isize) = blast_seq_loc_node_free(*ptrs.offset((i + 1) as isize));
            } else {
                curr_tail = *ptrs.offset((i + 1) as isize);
            }
            i += 1;
        }
    }

    /* Rebuild the linked list */
    {
        let mut tail: *mut BlastSeqLoc = *mask_loc;
        i = 1;
        while i < num_elems {
            if !(*ptrs.offset(i as isize)).is_null() {
                (*tail).next = *ptrs.offset(i as isize);
                tail = *ptrs.offset(i as isize);
            }
            i += 1;
        }
        (*tail).next = null_mut();
    }
    sfree!(ptrs);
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
pub unsafe extern "C-unwind" fn blast_complement_mask_locations(
    program_number: EBlastProgramType,
    query_info: *const BlastQueryInfo,
    mask_loc: *const BlastMaskLoc,
    complement_mask: *mut *mut BlastSeqLoc,
) -> i16 {
    let mut context: i32;
    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;
    /* Pointer to the tail of the complement_mask
    linked list */
    let mut tail: *mut BlastSeqLoc = null_mut();

    if complement_mask.is_null() {
        return -1;
    }

    *complement_mask = null_mut();

    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        let mut first: Boolean = TRUE; /* Specifies beginning of query. */
        let mut last_interval_open: Boolean = TRUE; /* if TRUE last interval needs to be closed. */
        let start_offset: i32;
        let end_offset: i32;
        let mut filter_start: i32;
        let mut filter_end: i32;
        let mut left: i32 = 0;
        let mut right: i32; /* Used for left/right extent of a region. */
        let mut loc: *mut BlastSeqLoc = null_mut();

        if (*(*query_info).contexts.offset(context as isize)).is_valid == FALSE {
            context += 1;
            continue;
        }

        start_offset = (*(*query_info).contexts.offset(context as isize)).query_offset;
        end_offset = (*(*query_info).contexts.offset(context as isize)).query_length + start_offset - 1;
        debug_assert!(start_offset <= end_offset);

        /* mask_loc NULL is simply the case that NULL was passed in, which we
        take to mean that nothing on query is masked. */
        if mask_loc.is_null() || (*(*mask_loc).seqloc_array.offset(context as isize)).is_null() {
            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail = blast_seq_loc_new(
                if !tail.is_null() { &raw mut tail } else { complement_mask },
                start_offset,
                end_offset,
            );
            context += 1;
            continue;
        }

        if blast_is_reverse_strand(k_is_nucl, context) != 0 {
            blast_seq_loc_list_reverse((*mask_loc).seqloc_array.offset(context as isize));
        }
        loc = *(*mask_loc).seqloc_array.offset(context as isize);

        first = TRUE;
        while !loc.is_null() {
            let seq_range: *mut SSeqRange = (*loc).ssr;
            if blast_is_reverse_strand(k_is_nucl, context) != 0 {
                filter_start = end_offset - (*seq_range).right;
                filter_end = end_offset - (*seq_range).left;
            } else {
                filter_start = start_offset + (*seq_range).left;
                filter_end = start_offset + (*seq_range).right;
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
                    loc = (*loc).next;
                    continue;
                }
            }

            right = filter_start - 1;

            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail =
                blast_seq_loc_new(if !tail.is_null() { &raw mut tail } else { complement_mask }, left, right);
            if filter_end >= end_offset {
                /* last masked region at end of sequence */
                last_interval_open = FALSE;
                break;
            } else {
                left = filter_end + 1;
            }
            loc = (*loc).next;
        }

        if last_interval_open != 0 {
            /* Need to finish SSeqRange* for last interval. */
            right = end_offset;
            /* Cache the tail of the list to avoid the overhead of traversing the
             * list when appending to it */
            tail =
                blast_seq_loc_new(if !tail.is_null() { &raw mut tail } else { complement_mask }, left, right);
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
pub unsafe extern "C-unwind" fn blast_set_up_filter(
    program_number: EBlastProgramType,
    sequence: *mut u8,
    length: i32,
    offset: i32,
    filter_options: *const SBlastFilterOptions,
    seqloc_retval: *mut *mut BlastSeqLoc,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut status: i16 = 0; /* return value. */

    debug_assert!(!filter_options.is_null());
    debug_assert!(!seqloc_retval.is_null());

    *seqloc_retval = null_mut();

    status = s_blast_filter_options_validate(program_number, filter_options, blast_message);
    if status != 0 {
        return status;
    }

    if !(*filter_options).seg_options.is_null() {
        let seg_options: *mut SSegOptions = (*filter_options).seg_options;
        let mut sparamsp = seg_parameters_new_aa();
        sparamsp.overlaps = TRUE;
        if (*seg_options).window > 0 {
            sparamsp.window = (*seg_options).window;
        }
        if (*seg_options).locut > 0.0 {
            sparamsp.locut = (*seg_options).locut;
        }
        if (*seg_options).hicut > 0.0 {
            sparamsp.hicut = (*seg_options).hicut;
        }

        let sequence = core::slice::from_raw_parts(sequence, length.max(0) as usize);
        *seqloc_retval = seq_buffer_seg(sequence, offset, &mut sparamsp).release();
    }

    if !(*filter_options).read_quality_options.is_null() {
        status = filter_queries_for_mapping(
            sequence,
            length,
            offset,
            (*filter_options).read_quality_options,
            seqloc_retval,
        );
    }

    status
}

/// Converts reverse strand coordinates to forward strand in place.
/// @param masks BlastSeqLoc to be reversed [in|out]
/// @param query_length length of query [in]
pub unsafe extern "C-unwind" fn blast_seq_loc_reverse(mut masks: *mut BlastSeqLoc, query_length: i32) {
    while !masks.is_null() {
        (*(*masks).ssr).left = query_length - 1 - (*(*masks).ssr).right;
        (*(*masks).ssr).right = query_length - 1 - (*(*masks).ssr).left;
        masks = (*masks).next;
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
pub unsafe extern "C-unwind" fn s_get_filtering_locations_for_one_context(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    context: i32,
    program_number: EBlastProgramType,
    filter_options: *const SBlastFilterOptions,
    filter_out: *mut *mut BlastSeqLoc,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut status: i16 = 0;
    let mut query_length: i32 = 0; /* Length of query described by SeqLocPtr. */
    let context_offset: i32;
    let buffer: *mut u8; /* holds sequence for plus strand or protein. */

    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;

    context_offset = (*(*query_info).contexts.offset(context as isize)).query_offset;
    buffer = (*query_blk).sequence.offset(context_offset as isize);

    if (*(*query_info).contexts.offset(context as isize)).is_valid == FALSE {
        return 0;
    }

    query_length = (*(*query_info).contexts.offset(context as isize)).query_length;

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
        blast_seq_loc_reverse(*filter_out, query_length);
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
        let mut lcase_mask_slp: *mut BlastSeqLoc = null_mut();
        if !(*query_blk).lcase_mask.is_null() && !(*(*query_blk).lcase_mask).seqloc_array.is_null() {
            debug_assert!(context < (*(*query_blk).lcase_mask).total_size);
            lcase_mask_slp = *(*(*query_blk).lcase_mask).seqloc_array.offset(context as isize);
            /* Set location list to NULL, to allow safe memory deallocation,
            ownership transferred to filter_out below. */
            *(*(*query_blk).lcase_mask).seqloc_array.offset(context as isize) = null_mut();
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
pub unsafe extern "C-unwind" fn blast_set_up_get_filtering_locations(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    program_number: EBlastProgramType,
    filter_options: *const SBlastFilterOptions,
    filter_maskloc: *mut *mut BlastMaskLoc,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut status: i16 = 0;
    let mut context: i32 = 0; /* loop variable. */
    let k_num_contexts: i32 = (*query_info).last_context + 1;

    debug_assert!(!query_info.is_null() && !query_blk.is_null() && !filter_maskloc.is_null());

    debug_assert!(!blast_message.is_null());
    debug_assert!(
        k_num_contexts as u32
            == (*query_info).num_queries as u32 * blast_get_number_of_contexts(program_number)
    );
    *filter_maskloc = blast_mask_loc_new(k_num_contexts);

    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        let mut filter_per_context: *mut BlastSeqLoc = null_mut();
        status = s_get_filtering_locations_for_one_context(
            query_blk,
            query_info,
            context,
            program_number,
            filter_options,
            &raw mut filter_per_context,
            blast_message,
        );
        if status != 0 {
            blast_message_write(blast_message, eBlastSevError, context, c"Failure at filtering".as_ptr());
            return status;
        }

        /* NB: for translated searches filter locations are returned in
        protein coordinates, because the DNA lengths of sequences are
        not available here. The caller must take care of converting
        them back to nucleotide coordinates. */
        *(**filter_maskloc).seqloc_array.offset(context as isize) = filter_per_context;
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
    mut mask_loc: *const BlastSeqLoc,
    reverse: Boolean,
    offset: i32,
) {
    let k_masking_letter: u8 = (if is_na != 0 { kNuclMask as i32 } else { kProtMask as i32 }) as u8;
    debug_assert!(!buffer.is_null());
    while !mask_loc.is_null() {
        let mut index: i32;
        let mut start: i32;
        let mut stop: i32;

        if reverse != 0 {
            start = length - 1 - (*(*mask_loc).ssr).right;
            stop = length - 1 - (*(*mask_loc).ssr).left;
        } else {
            start = (*(*mask_loc).ssr).left;
            stop = (*(*mask_loc).ssr).right;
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
        mask_loc = (*mask_loc).next;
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
    query_info: *const BlastQueryInfo,
    filter_maskloc: *const BlastMaskLoc,
    program_number: EBlastProgramType,
) {
    let k_is_nucl: Boolean =
        (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping) as Boolean;
    let mut context: i32; /* loop variable. */
    let total_length: i32;
    let mut has_mask: Boolean = FALSE; /* Check for whether filter_maskloc is empty. */
    let mut index: i32; /* loop variable. */

    debug_assert!(!query_blk.is_null());
    debug_assert!(!query_info.is_null());
    debug_assert!(!filter_maskloc.is_null());

    index = 0;
    while index < (*filter_maskloc).total_size {
        if !(*(*filter_maskloc).seqloc_array.offset(index as isize)).is_null() {
            has_mask = TRUE;
            break;
        }
        index += 1;
    }
    if has_mask == FALSE {
        return;
    }

    total_length = (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_offset
        + (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_length
        + 2;
    (*query_blk).sequence_start_nomask =
        blast_mem_dup((*query_blk).sequence_start.cast(), total_length as usize).cast();
    (*query_blk).sequence_nomask = (*query_blk).sequence_start_nomask.add(1);
    (*query_blk).nomask_allocated = TRUE;

    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        let mut query_length: i32 = 0;
        let mut context_offset: i32 = 0;
        let mut buffer: *mut u8 = null_mut(); /* holds sequence */

        if (*(*query_info).contexts.offset(context as isize)).is_valid == FALSE {
            context += 1;
            continue;
        }

        query_length = (*(*query_info).contexts.offset(context as isize)).query_length;

        context_offset = (*(*query_info).contexts.offset(context as isize)).query_offset;
        buffer = (*query_blk).sequence.offset(context_offset as isize);
        debug_assert!(!buffer.is_null());

        blast_mask_the_residues(
            buffer,
            query_length,
            k_is_nucl,
            *(*filter_maskloc).seqloc_array.offset(context as isize),
            blast_is_reverse_strand(k_is_nucl, context),
            0,
        );
        context += 1;
    }
}

/// Owner of a list of `BlastSeqLoc`
pub struct CBlastSeqLoc {
    m_Head: *mut BlastSeqLoc,
    /// The last node, to append in constant time. Null if it has to be searched for
    m_Tail: *mut BlastSeqLoc,
}

unsafe impl Send for CBlastSeqLoc {}
unsafe impl Sync for CBlastSeqLoc {}

impl Default for CBlastSeqLoc {
    fn default() -> Self {
        CBlastSeqLoc { m_Head: null_mut(), m_Tail: null_mut() }
    }
}

// Safety of the functions: the lists come from functions of the core, and only the object uses its list
impl CBlastSeqLoc {
    /// Takes ownership.
    ///
    /// # Safety
    /// The list has to come from the core, and nothing else may free or change it.
    pub unsafe fn from_ptr(m_Head: *mut BlastSeqLoc) -> Self {
        CBlastSeqLoc { m_Head, m_Tail: null_mut() }
    }

    /// For functions of the core that only read it
    pub fn get(&self) -> *mut BlastSeqLoc {
        self.m_Head
    }

    pub fn is_empty(&self) -> bool {
        self.m_Head.is_null()
    }

    /// Adds a range before the others
    pub fn push_front(&mut self, left: i32, right: i32) {
        // Safety: the new element owns the list there was
        unsafe {
            let loc: *mut BlastSeqLoc = calloc(1, size_of::<BlastSeqLoc>()).cast();
            (*loc).ssr = calloc(1, size_of::<SSeqRange>()).cast();
            *(*loc).ssr = SSeqRange { left, right };
            (*loc).next = self.m_Head;
            self.m_Head = loc;
            if (*loc).next.is_null() {
                self.m_Tail = loc;
            }
        }
    }

    /// `BlastSeqLocNew()`
    pub fn push(&mut self, from: i32, to: i32) {
        let head = if self.m_Tail.is_null() { &mut self.m_Head } else { &mut self.m_Tail };
        self.m_Tail = unsafe { blast_seq_loc_new(head, from, to) };
    }

    /// `BlastSeqLocAppend()`
    pub fn append(&mut self, other: CBlastSeqLoc) {
        let tail = other.m_Tail;
        let head = if self.m_Tail.is_null() { &mut self.m_Head } else { &mut self.m_Tail };
        unsafe { blast_seq_loc_append(head, other.release()) };
        self.m_Tail = tail;
    }

    pub fn iter(&self) -> impl Iterator<Item = &SSeqRange> {
        core::iter::successors(unsafe { self.m_Head.as_ref() }, |loc| unsafe { loc.next.as_ref() }).map(|loc| unsafe { &*loc.ssr })
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut SSeqRange> {
        let mut loc = self.m_Head;
        core::iter::from_fn(move || {
            let this = unsafe { loc.as_ref() }?;
            loc = this.next;
            Some(unsafe { &mut *this.ssr })
        })
    }

    /// `BlastSeqLocCombine()`
    pub fn combine(&mut self, link_value: i32) {
        self.m_Tail = null_mut();
        unsafe { blast_seq_loc_combine(&mut self.m_Head, link_value) };
    }

    /// `BlastSeqLoc_RestrictToInterval()`
    pub fn restrict_to_interval(&mut self, from: i32, to: i32) {
        self.m_Tail = null_mut();
        unsafe { blast_seq_loc_restrict_to_interval(&mut self.m_Head, from, to) };
    }

    /// Gives up the ownership.
    pub fn release(self) -> *mut BlastSeqLoc {
        core::mem::ManuallyDrop::new(self).m_Head
    }
}

impl Drop for CBlastSeqLoc {
    fn drop(&mut self) {
        unsafe { blast_seq_loc_free(self.m_Head) };
    }
}
