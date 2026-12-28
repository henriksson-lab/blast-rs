// serial: conversion of objects between the text and binary forms of ASN.1.
#include <ncbi_pch.hpp>
#include <objects/blast/blast__.hpp>
#include <objects/blastdb/Blast_def_line_set.hpp>
#include <objects/general/User_object.hpp>
#include <objects/scoremat/PssmWithParameters.hpp>
#include <objects/seq/Seq_annot.hpp>
#include <objects/seqalign/Seq_align_set.hpp>
#include <objects/seqcode/Seq_code_set.hpp>
#include <objects/seqfeat/Genetic_code_table.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <serial/objistrasn.hpp>
#include <serial/objistrasnb.hpp>
#include <serial/objostrasn.hpp>
#include <serial/objostrasnb.hpp>
#include <serial/serial.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

static CRef<CSerialObject> s_New(const string& t)
{
    CSerialObject* r = nullptr;
    if (t == "User-object") r = new CUser_object;
    if (t == "Seq-entry") r = new CSeq_entry;
    if (t == "Seq-annot") r = new CSeq_annot;
    if (t == "Seq-align-set") r = new CSeq_align_set;
    if (t == "PssmWithParameters") r = new CPssmWithParameters;
    if (t == "Blast-def-line-set") r = new CBlast_def_line_set;
    if (t == "Blast4-archive") r = new CBlast4_archive;
    if (t == "Blast4-request") r = new CBlast4_request;
    if (t == "Blast4-reply") r = new CBlast4_reply;
    if (t == "Genetic-code-table") r = new CGenetic_code_table;
    if (t == "Seq-code-set") r = new CSeq_code_set;
    return CRef<CSerialObject>(r);
}

extern "C" const char* cxx_asn_convert(const char* type, const char* data, size_t len, int from_text, int to_text, size_t* n)
{
    static thread_local string result;
    try {
        CRef<CSerialObject> obj = s_New(type);
        unique_ptr<CObjectIStream> in;
        if (from_text) {
            in.reset(new CObjectIStreamAsn(data, len, eFNP_Replace));
        } else {
            in.reset(new CObjectIStreamAsnBinary(data, len, eFNP_Replace));
        }
        in->Read(obj.GetPointer(), obj->GetThisTypeInfo());
        ostringstream os;
        {
            unique_ptr<CObjectOStream> out;
            if (to_text) {
                out.reset(new CObjectOStreamAsn(os, eFNP_Replace));
            } else {
                out.reset(new CObjectOStreamAsnBinary(os, eFNP_Replace));
            }
            out->Write(obj.GetPointer(), obj->GetThisTypeInfo());
        }
        result = os.str();
    } catch (exception& e) {
        result = string("exception: ") + e.what();
    }
    *n = result.size();
    return result.data();
}
