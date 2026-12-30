//! objmgr/split_parser: chunks of an entry from what ID2 sends.
use super::objmgr_exception::*;
use super::tse_chunk_info::*;
use super::tse_info::*;
use crate::NCBI_THROW;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqsplit::*;
use crate::objects::*;
use crate::util::range::TSeqRange;
use crate::STR;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::Arc;

pub struct CSplitParser;

fn s_gi_handle(gi: TGi) -> CSeq_id_Handle {
    CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(gi))
}

fn s_gi_range(r: &CID2S_Gi_Range) -> impl Iterator<Item = CSeq_id_Handle> {
    let start = r.start;
    (0..r.get_count()).map(move |n| s_gi_handle(start + n as TGi))
}

/// `ForEach` of the ids of sequences
fn s_for_each(ids: &CID2S_Bioseq_Ids, mut func: impl FnMut(CSeq_id_Handle)) -> Result<(), CException> {
    for e in &ids.0 {
        match e {
            CID2S_Bioseq_Ids_C_E::e_Gi(gi) => func(s_gi_handle(*gi)),
            CID2S_Bioseq_Ids_C_E::e_Seq_id(id) => func(CSeq_id_Handle::get_handle(id)),
            CID2S_Bioseq_Ids_C_E::e_Gi_range(r) => s_gi_range(r).for_each(&mut func),
            _ => NCBI_THROW!(CLoaderException, eOtherError, "unknown bioseq id type"),
        }
    }
    Ok(())
}

/// Places of sequences and sets
fn s_for_each_place(bioseqs: &Option<CID2S_Bioseq_Ids>, bioseq_sets: &Option<CID2S_Bioseq_set_Ids>, mut func: impl FnMut(TPlace)) -> Result<(), CException> {
    if let Some(ids) = bioseqs {
        s_for_each(ids, |id| func((Some(id), 0)))?;
    }
    bioseq_sets.iter().flat_map(|x| &x.0).for_each(|id| func((None, *id)));
    Ok(())
}

impl CSplitParser {
    pub fn attach(tse: &CTSE_Info, mut split: CID2S_Split_Info) -> Result<(), CException> {
        if tse.has_no_seq_entry()
            && let Some(skeleton) = split.skeleton.take()
        {
            tse.set_seq_entry(Arc::new(skeleton))?;
        }
        let sinfo = tse.get_split_info()?;
        for it in &split.chunks {
            sinfo.add_chunk(Arc::new(Self::parse(it)?))?;
        }
        Ok(())
    }

    pub fn parse(info: &CID2S_Chunk_Info) -> Result<CTSE_Chunk_Info, CException> {
        use CID2S_Chunk_Content::*;
        let mut ret = CTSE_Chunk_Info::new(info.id.0);
        for content in &info.content {
            match content {
                e_not_set => {}
                e_Seq_descr(place) => s_for_each_place(&place.bioseqs, &place.bioseq_sets, |x| ret.x_add_desc_info(place.type_mask, x))?,
                e_Seq_annot(annot) => Self::x_attach_annot(&mut ret, annot),
                e_Seq_annot_place(place) => s_for_each_place(&place.bioseqs, &place.bioseq_sets, |x| ret.x_add_annot_place(x))?,
                e_Seq_data(data) => {
                    let mut loc = vec![];
                    Self::x_parse_location(&mut loc, &data.0);
                    ret.x_add_seq_data(loc);
                }
                e_Bioseq_place(places) => {
                    for place in places {
                        ret.x_add_bioseq_place(place.bioseq_set);
                        s_for_each(&place.seq_ids, |id| ret.x_add_bioseq_id(id))?;
                    }
                }
                e_Seq_assembly(place) => s_for_each(&place.bioseqs, |id| ret.x_add_assembly_info(id))?,
                e_Feat_ids(ids) => ids.iter().for_each(|x| Self::x_attach_feat_ids(&mut ret, x)),
                _ => {
                    static s_Once: AtomicBool = AtomicBool::new(false);
                    if !s_Once.swap(true, Relaxed) {
                        err_post_x(1412, 1, eDiag_Error, &STR!("ID2 Split parser: Unexpected split data: ", (content.which() as i32).to_string()));
                    }
                }
            }
        }
        Ok(ret)
    }

    fn x_get_types(type_: &CID2S_Feat_type_Info) -> Vec<SAnnotTypeSelector> {
        match &type_.subtypes {
            Some(subtypes) => subtypes.iter().map(|x| SAnnotTypeSelector::FeatSubtype(*x)).collect(),
            None => vec![SAnnotTypeSelector::FeatType(type_.type_)],
        }
    }

    fn x_attach_annot(chunk: &mut CTSE_Chunk_Info, annot: &CID2S_Seq_annot_Info) {
        let name: CAnnotName = annot.name.clone().filter(|x| !x.is_empty());
        let mut loc = vec![];
        if let Some(seq_loc) = &annot.seq_loc {
            Self::x_parse_location(&mut loc, seq_loc);
        }
        if annot.align.is_some() || annot.graph.is_some() {
            chunk.x_add_annot_type(&name, SAnnotTypeSelector::Other, &loc);
        }
        for type_ in annot.feat.iter().flatten() {
            if type_.subtypes.is_none() && type_.type_ == 0 {
                chunk.x_add_annot_type(&name, SAnnotTypeSelector::Seq_table, &loc);
                continue;
            }
            for sel in Self::x_get_types(type_) {
                chunk.x_add_annot_type(&name, sel, &loc);
            }
        }
    }

    fn x_attach_feat_ids(chunk: &mut CTSE_Chunk_Info, ids: &CID2S_Seq_feat_Ids_Info) {
        chunk.x_add_feat_ids();
        for (types, id_type) in [(&ids.feat_types, eFeatId_id), (&ids.xref_types, eFeatId_xref)] {
            for sel in types.iter().flatten().flat_map(Self::x_get_types) {
                if let Some(local_ids) = &ids.local_ids {
                    chunk.x_add_feat_ids_of_type(sel, local_ids.iter().map(|x| TFeatId::Int(*x)), id_type);
                }
                if let Some(local_str_ids) = &ids.local_str_ids {
                    chunk.x_add_feat_ids_of_type(sel, local_str_ids.iter().map(|x| TFeatId::Str(x.clone())), id_type);
                }
            }
        }
    }

    fn x_parse_location(vec: &mut TLocationSet, loc: &CID2S_Seq_loc) {
        use CID2S_Seq_loc::*;
        let interval = |id: &CSeq_id_Handle, start: TSeqPos, length: TSeqPos| (id.clone(), TSeqRange::new(start, start.wrapping_add(length).wrapping_sub(1)));
        match loc {
            e_Whole_gi(gi) => vec.push((s_gi_handle(*gi), TSeqRange::get_whole())),
            e_Whole_seq_id(id) => vec.push((CSeq_id_Handle::get_handle(id), TSeqRange::get_whole())),
            e_Whole_gi_range(wr) => vec.extend(s_gi_range(wr).map(|id| (id, TSeqRange::get_whole()))),
            e_Gi_interval(x) => vec.push(interval(&s_gi_handle(x.gi), x.start, x.get_length())),
            e_Seq_id_interval(x) => vec.push(interval(&CSeq_id_Handle::get_handle(&x.seq_id), x.start as TSeqPos, x.get_length() as TSeqPos)),
            e_Gi_ints(ints) => {
                let id = s_gi_handle(ints.gi);
                vec.extend(ints.ints.iter().map(|x| interval(&id, x.start, x.get_length())));
            }
            e_Seq_id_ints(ints) => {
                let id = CSeq_id_Handle::get_handle(&ints.seq_id);
                vec.extend(ints.ints.iter().map(|x| interval(&id, x.start, x.get_length())));
            }
            e_Loc_set(loc_set) => loc_set.iter().for_each(|it| Self::x_parse_location(vec, it)),
            e_not_set => {}
        }
    }

    pub fn load(chunk: &CTSE_Chunk_Info, id2_chunk: CID2S_Chunk) -> Result<(), CException> {
        for data in id2_chunk.data {
            let place: TPlace = match &data.id {
                CID2S_Chunk_Data_C_Id::e_Gi(gi) => (Some(s_gi_handle(*gi)), 0),
                CID2S_Chunk_Data_C_Id::e_Seq_id(id) => (Some(CSeq_id_Handle::get_handle(id)), 0),
                CID2S_Chunk_Data_C_Id::e_Bioseq_set(id) => (None, *id),
                _ => NCBI_THROW!(CLoaderException, eOtherError, "Unexpected place type"),
            };
            if let Some(descr) = data.descr {
                chunk.x_load_descr(&place, descr.0)?;
            }
            for it in data.annots.into_iter().flatten() {
                chunk.x_load_annot(&place, it)?;
            }
            if let Some(assembly) = data.assembly {
                let Some(id) = &place.0 else {
                    NCBI_THROW!(CLoaderException, eOtherError, "assembly not allowed in bioseq-sets");
                };
                chunk.x_load_assembly(id, assembly)?;
            }
            if data.seq_map.is_some_and(|x| !x.is_empty()) {
                NCBI_THROW!(CLoaderException, eOtherError, "split seq-map is not supported");
            }
            for piece in data.seq_data.into_iter().flatten() {
                chunk.x_load_sequence(&place, piece.start, piece.data)?;
            }
            if let Some(bioseqs) = data.bioseqs.filter(|x| !x.is_empty()) {
                chunk.x_load_bioseqs(&place, bioseqs)?;
            }
        }
        Ok(())
    }
}
