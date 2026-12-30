//! serial: reading and writing of ASN.1 objects.
//!
//! The original describes each type in run-time tables that its streams walk. Here the macros in
//! `macros.rs` make a reader and a writer for each type, generic over the stream, that make the
//! same sequence of stream calls.
pub mod frames;
pub mod rpcbase;
pub mod macros;
pub mod objectinfo;
pub mod objistrasn;
pub mod objistrasnb;
pub mod objistrxml;
pub mod objostrasn;
pub mod objostrasnb;
pub mod objostrjson;
pub mod objostrxml;

pub use crate::corelib::ncbiexpt::CException;
pub use crate::corelib::string;
use objectinfo::{EPrimitiveValue, throw_incompatible_value};
use std::any::Any;
use std::collections::BTreeSet;
use std::marker::PhantomData;

/// A CHOICE holds another variant than the one asked for.
pub struct CInvalidChoiceSelection;
impl CInvalidChoiceSelection {
    pub const eFail: i32 = 0;

    /// `ThrowInvalidSelection()`, for example of `"CSeq_id::GetGi()"`, `"NCBI-Seqloc::Seq-id"` and the name of the variant there is
    pub fn throw<T>(method: &str, name: &str, variant: &str) -> Result<T, CException> {
        crate::NCBI_THROW!(CInvalidChoiceSelection, eFail, format!("{method}: Invalid choice selection: {name}.{variant}"))
    }
}

/// Thrown by the getter of a member that is not set.
pub struct CUnassignedMember;
impl CUnassignedMember {
    pub const eGet: i32 = 0;

    /// `ThrowUnassigned()`, for example of `"CBioseq::GetDescr()"` and `"NCBI-Sequence::Bioseq.descr"`
    pub fn get<'a, T>(member: &'a Option<T>, method: &str, name: &str) -> Result<&'a T, CException> {
        member.as_ref().ok_or_else(|| {
            let msg = format!("{method}: Attempt to get unassigned member {name}");
            CException::new(file!(), line!(), "CUnassignedMember", Self::eGet, msg.into_bytes()).code_string("eGet")
        })
    }
}

pub struct CSerialException;
impl CSerialException {
    pub const eNotImplemented: i32 = 0;
    pub const eEOF: i32 = 1;
    pub const eIoError: i32 = 2;
    pub const eFormatError: i32 = 3;
    pub const eOverflow: i32 = 4;
    pub const eInvalidData: i32 = 5;
    pub const eIllegalCall: i32 = 6;
    pub const eFail: i32 = 7;
    pub const eNotOpen: i32 = 8;
    pub const eMissingValue: i32 = 9;

    /// `GetErrCodeString()`
    pub fn get_err_code_string(code: i32) -> &'static str {
        const NAMES: [&str; 10] = ["eNotImplemented", "eEOF", "eIoError", "eFormatError", "eOverflow", "eInvalidData", "eIllegalCall", "eFail", "eNotOpen", "eMissingValue"];
        NAMES[code as usize]
    }
}

pub type EStringType = i32;
pub const eStringTypeVisible: EStringType = 0;
pub const eStringTypeUTF8: EStringType = 1;

/// `CEnumeratedTypeValues`: the names of an enumeration.
pub trait CEnumeratedTypeValues {
    const NAME: &'static str;
    /// True for a named INTEGER, which allows other values as well.
    const IS_INTEGER: bool;
    const VALUES: &'static [(&'static str, i32)];

    fn find_name(value: i32) -> Option<&'static str> {
        Self::VALUES.iter().find(|v| v.1 == value).map(|v| v.0)
    }

    /// `FindValue`: the value of a name, also of one that starts with a capital letter here
    fn find_value(name: &[u8]) -> Result<i32, CException> {
        let find = |name: &[u8]| Self::VALUES.iter().find(|v| v.0.as_bytes() == name).map(|v| v.1);
        let mut name_alt = name.to_vec();
        if let Some(c) = name_alt.first_mut() {
            c.make_ascii_uppercase();
        }
        match find(name).or_else(|| find(&name_alt)) {
            Some(value) => Ok(value),
            None => crate::NCBI_THROW!(CSerialException, eInvalidData, crate::STR!("invalid value of enumerated type: ", name)),
        }
    }
}

/// Input stream of any format. `names` are the members of the class or choice at hand, `items` has their types as well.
/// Types without a name have an empty one.
pub trait CObjectIStream {
    fn begin_class(&mut self, name: &'static str, random_order: bool) -> Result<(), CException>;
    /// The index of the next member, none at the end. In a sequence it must be at least `pos`.
    fn begin_class_member(&mut self, names: &[&'static str], items: TItems, pos: usize) -> Result<Option<usize>, CException>;
    /// `ReadPointerType()`, for optional objects and elements of a container: nothing in place of the object
    fn is_null_pointer(&mut self) -> Result<bool, CException> {
        Ok(false)
    }
    fn end_class_member(&mut self) -> Result<(), CException>;
    fn end_class(&mut self) -> Result<(), CException>;
    fn begin_choice(&mut self, _name: &'static str) -> Result<(), CException> {
        Ok(())
    }
    fn begin_choice_variant(&mut self, names: &[&'static str], items: TItems) -> Result<usize, CException>;
    fn end_choice_variant(&mut self) -> Result<(), CException>;
    fn end_choice(&mut self) -> Result<(), CException> {
        Ok(())
    }
    /// Around a type that only names another one.
    fn begin_named_type(&mut self, _name: &'static str) -> Result<(), CException> {
        Ok(())
    }
    fn end_named_type(&mut self) -> Result<(), CException> {
        Ok(())
    }
    fn begin_container(&mut self, random_order: bool, element_type: &CTypeInfo) -> Result<(), CException>;
    fn begin_container_element(&mut self, element_type: &CTypeInfo) -> Result<bool, CException>;
    fn end_container_element(&mut self, _element_type: &CTypeInfo) -> Result<(), CException> {
        Ok(())
    }
    fn end_container(&mut self, element_type: &CTypeInfo) -> Result<(), CException>;
    /// `size` (in bytes) and `signed` describe the C++ type, which must be able to hold the number.
    fn read_number(&mut self, size: usize, signed: bool) -> Result<i128, CException>;
    fn read_enum<V: CEnumeratedTypeValues>(&mut self) -> Result<i32, CException>;
    fn read_bool(&mut self) -> Result<bool, CException>;
    fn read_double(&mut self) -> Result<f64, CException>;
    fn read_null(&mut self) -> Result<(), CException>;
    fn read_string(&mut self, t: EStringType) -> Result<string, CException>;
    fn read_string_store(&mut self) -> Result<string, CException>;
    fn read_byte_block(&mut self) -> Result<Vec<u8>, CException>;
    fn read_bit_string(&mut self) -> Result<Vec<bool>, CException>;
    fn throw_error(&self, code: i32, msg: String) -> CException;
    fn get_stack_depth(&self) -> usize {
        0
    }
    /// Back to a depth of before an error
    fn unwind(&mut self, _depth: usize) {}
}

/// `ReadWithSetFlagMember()`: a value that is missing in its tag leaves an optional member unset. The original has no flag
/// for members that it has a `CRef` for.
#[cold]
pub fn missing_value(e: CException, member_type: &CTypeInfo, optional: bool, name: &'static str) -> Result<(), CException> {
    if member_type.is_pointer() || !e.will_be_serial() {
        return Err(e);
    }
    if !e.is_a("CSerialException") || e.m_err_code != CSerialException::eMissingValue {
        return Err(e.frame(frames::eWhileReading(name)));
    }
    if optional {
        return Ok(());
    }
    // the rest of the frames are of the new exception
    let e = e.end_of_frames(3, None, |_, _| unreachable!("this is not the end of the data"));
    Err(e.rethrow(file!(), line!(), "CSerialException", CSerialException::eFormatError, "eFormatError", format!("missing value {name}").into_bytes()))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ETypeFamily {
    eTypeFamilyPrimitive,
    eTypeFamilyClass,
    eTypeFamilyChoice,
    eTypeFamilyContainer,
}
pub use ETypeFamily::*;

/// `CItemInfo`: a member of a class or a variant of a choice
#[derive(Clone, Copy, Debug)]
pub struct CItemInfo {
    pub name: &'static str,
    pub type_info: CTypeInfo,
}

/// `CItemsInfo`. A function, as types can contain themselves.
pub type TItems = fn() -> &'static [CItemInfo];

/// What the streams ask of `CTypeInfo`; pointers are followed already.
#[derive(Clone, Copy, Debug)]
pub struct CTypeInfo {
    /// Empty for types without a name of their own in the specification.
    pub name: &'static str,
    /// Of the type that a type with only another name stands for (`GetRealTypeInfo()`)
    pub real_name: &'static str,
    pub family: ETypeFamily,
    /// Family and real name of a container's elements.
    pub element: Option<(ETypeFamily, &'static str)>,
    /// Of the class or choice that the type is, names, or is a container of
    pub items: Option<TItems>,
}

impl CTypeInfo {
    pub const fn new(name: &'static str, family: ETypeFamily) -> Self {
        CTypeInfo { name, real_name: name, family, element: None, items: None }
    }
    pub const fn with_items(name: &'static str, family: ETypeFamily, items: TItems) -> Self {
        CTypeInfo { name, real_name: name, family, element: None, items: Some(items) }
    }
    /// A named container is a class with one member in the original, any other alias a pointer to the type.
    pub const fn alias(name: &'static str, of: &CTypeInfo) -> Self {
        match of.family {
            eTypeFamilyContainer => CTypeInfo::new(name, eTypeFamilyClass),
            family => CTypeInfo { name, real_name: of.real_name, family, element: None, items: of.items },
        }
    }
    pub const fn container(element: &CTypeInfo) -> Self {
        CTypeInfo { name: "", real_name: "", family: eTypeFamilyContainer, element: Some((element.family, element.real_name)), items: element.items }
    }
    /// Whether the original has a `CRef` for optional members of the type
    pub const fn is_pointer(&self) -> bool {
        matches!(self.family, eTypeFamilyClass | eTypeFamilyChoice)
    }
    /// `WillHaveName()`
    pub const fn will_have_name(&self) -> bool {
        !self.name.is_empty()
    }
}

/// Output stream of any format. Types without a name have an empty one.
pub trait CObjectOStream {
    /// `IsWritingDefaultValuesEnforced()`: write members that have their default because they weren't set.
    const WRITING_DEFAULT_VALUES_ENFORCED: bool = false;

    fn begin_class(&mut self, name: &'static str, random_order: bool);
    fn begin_class_member(&mut self, name: &'static str, index: usize, member_type: &CTypeInfo);
    fn end_class_member(&mut self);
    fn end_class(&mut self);
    fn begin_choice(&mut self, _name: &'static str) {}
    fn begin_choice_variant(&mut self, name: &'static str, index: usize, variant_type: &CTypeInfo);
    fn end_choice_variant(&mut self);
    fn end_choice(&mut self) {}
    /// Around a type that only names another one.
    fn begin_named_type(&mut self, _name: &'static str) {}
    fn end_named_type(&mut self) {}
    fn begin_container(&mut self, random_order: bool);
    fn begin_container_element(&mut self, element_type: &CTypeInfo);
    fn end_container_element(&mut self, _element_type: &CTypeInfo) {}
    fn end_container(&mut self);
    fn write_number(&mut self, v: i128);
    fn write_enum<V: CEnumeratedTypeValues>(&mut self, v: i32) -> Result<(), CException>;
    fn write_bool(&mut self, v: bool);
    fn write_double(&mut self, v: f64) -> Result<(), CException>;
    fn write_null(&mut self);
    fn write_string(&mut self, v: &string, t: EStringType) -> Result<(), CException>;
    fn write_string_store(&mut self, v: &string) -> Result<(), CException>;
    fn write_byte_block(&mut self, v: &[u8]);
    fn write_bit_string(&mut self, v: &[bool]);
}

/// `CSerialObject`: a type from an ASN.1 specification.
pub trait CSerialObject: Sized {
    /// Name in the specification.
    const NAME: &'static str;
    /// The specification's module, for types with a name.
    const MODULE: &'static str = "";
    const TYPE: CTypeInfo;
    fn read_object<I: CObjectIStream>(i: &mut I) -> Result<Self, CException>;
    fn write_object<O: CObjectOStream>(&self, o: &mut O) -> Result<(), CException>;
    /// Whether there is a member, a member of a member, and so on, with the names in `field`, which are separated by dots
    fn find_object_field(field: &[u8]) -> bool;
    /// Sets the member that `find_object_field()` has found.
    fn set_object_field(&mut self, field: &[u8], value: EPrimitiveValue) -> Result<(), CException>;
    /// Calls `f` with this object and all objects in it: what `CTypeIterator` finds
    fn iterate_objects(&mut self, f: &mut dyn FnMut(&mut dyn Any));
}

/// How a Rust type is stored; one ASN.1 type can have several C++ types and the other way round.
pub trait AsnCodec<T> {
    const TYPE: CTypeInfo = CTypeInfo::new("", eTypeFamilyPrimitive);
    /// Whether containers of the original have pointers to such elements
    const POINTER_ELEMENTS: bool = Self::TYPE.is_pointer();
    fn read<I: CObjectIStream>(i: &mut I) -> Result<T, CException>;
    fn write<O: CObjectOStream>(o: &mut O, v: &T) -> Result<(), CException>;
    /// `find_object_field()` for any type
    fn find_field(field: &[u8]) -> bool {
        field.is_empty()
    }
    /// `set_object_field()` for any type; here for a primitive one
    fn set_field(_v: &mut T, _field: &[u8], _value: EPrimitiveValue) -> Result<(), CException> {
        throw_incompatible_value()
    }
    /// `iterate_objects()` for any type; a primitive one has no objects
    fn iterate(_v: &mut T, _f: &mut dyn FnMut(&mut dyn Any)) {}
}

pub struct Int;
pub struct Bool;
pub struct Real;
pub struct Null;
pub struct Visible;
pub struct Utf8;
pub struct Store;
pub struct Octets;
pub struct Bits;
pub struct Obj;
pub struct EnumOf<V>(PhantomData<V>);
pub struct Boxed<C>(PhantomData<C>);
/// A shared value; `Arc::make_mut` to change it.
pub struct Shared<C>(PhantomData<C>);
pub struct SeqOf<C>(PhantomData<C>);
pub struct SetOf<C>(PhantomData<C>);
macro_rules! DEFINE_INT_CODEC {
    ($($t:ty),*) => {$(
        impl AsnCodec<$t> for Int {
            fn read<I: CObjectIStream>(i: &mut I) -> Result<$t, CException> {
                Ok(i.read_number(size_of::<$t>(), <$t>::MIN != 0)? as $t)
            }
            fn write<O: CObjectOStream>(o: &mut O, v: &$t) -> Result<(), CException> {
                o.write_number(*v as i128);
                Ok(())
            }
            fn set_field(v: &mut $t, _field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
                let result = match value {
                    EPrimitiveValue::Int4(value) => <$t>::try_from(value).ok(),
                    EPrimitiveValue::Int8(value) => <$t>::try_from(value).ok(),
                    _ => return throw_incompatible_value(),
                };
                match result {
                    Some(result) => *v = result,
                    None => crate::NCBI_THROW!(CSerialException, eOverflow, "integer overflow"),
                }
                Ok(())
            }
        }
    )*};
}
DEFINE_INT_CODEC!(i8, u8, i16, i32, u32, i64, u64);

macro_rules! DEFINE_CODEC {
    ($c:ident, $t:ty, |$i:ident| $read:expr, |$o:ident, $v:ident| $write:expr $(, $set:ident)?) => {
        impl AsnCodec<$t> for $c {
            fn read<I: CObjectIStream>($i: &mut I) -> Result<$t, CException> {
                $read
            }
            fn write<O: CObjectOStream>($o: &mut O, $v: &$t) -> Result<(), CException> {
                $write;
                Ok(())
            }
            $(fn set_field(v: &mut $t, _field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
                let EPrimitiveValue::$set(value) = value else { return throw_incompatible_value() };
                *v = value.to_owned();
                Ok(())
            })?
        }
    };
}
DEFINE_CODEC!(Bool, bool, |i| i.read_bool(), |o, v| o.write_bool(*v));
DEFINE_CODEC!(Real, f64, |i| i.read_double(), |o, v| o.write_double(*v)?, Double);
DEFINE_CODEC!(Null, (), |i| i.read_null(), |o, _v| o.write_null());
DEFINE_CODEC!(Visible, string, |i| i.read_string(eStringTypeVisible), |o, v| o.write_string(v, eStringTypeVisible)?, String);
DEFINE_CODEC!(Utf8, string, |i| i.read_string(eStringTypeUTF8), |o, v| o.write_string(v, eStringTypeUTF8)?, String);
DEFINE_CODEC!(Store, string, |i| i.read_string_store(), |o, v| o.write_string_store(v)?, String);
impl AsnCodec<Vec<u8>> for Octets {
    const POINTER_ELEMENTS: bool = true;
    fn read<I: CObjectIStream>(i: &mut I) -> Result<Vec<u8>, CException> {
        i.read_byte_block()
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &Vec<u8>) -> Result<(), CException> {
        o.write_byte_block(v);
        Ok(())
    }
    fn set_field(v: &mut Vec<u8>, _field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        match value {
            EPrimitiveValue::String(value) | EPrimitiveValue::OctetString(value) => v.clone_from(value),
            _ => return throw_incompatible_value(),
        }
        Ok(())
    }
}
DEFINE_CODEC!(Bits, Vec<bool>, |i| i.read_bit_string(), |o, v| o.write_bit_string(v));

impl<T: CSerialObject> AsnCodec<T> for Obj {
    const TYPE: CTypeInfo = T::TYPE;
    fn read<I: CObjectIStream>(i: &mut I) -> Result<T, CException> {
        T::read_object(i)
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &T) -> Result<(), CException> {
        v.write_object(o)
    }
    fn find_field(field: &[u8]) -> bool {
        T::find_object_field(field)
    }
    fn set_field(v: &mut T, field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        v.set_object_field(field, value)
    }
    fn iterate(v: &mut T, f: &mut dyn FnMut(&mut dyn Any)) {
        v.iterate_objects(f);
    }
}

impl<V: CEnumeratedTypeValues> AsnCodec<i32> for EnumOf<V> {
    const TYPE: CTypeInfo = CTypeInfo::new(V::NAME, eTypeFamilyPrimitive);
    fn read<I: CObjectIStream>(i: &mut I) -> Result<i32, CException> {
        i.read_enum::<V>()
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &i32) -> Result<(), CException> {
        o.write_enum::<V>(*v)
    }
    fn set_field(v: &mut i32, _field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        let value = match value {
            EPrimitiveValue::Int4(value) => value,
            EPrimitiveValue::Int8(value) => match i32::try_from(value) {
                Ok(value) => value,
                Err(_) => crate::NCBI_THROW!(CSerialException, eOverflow, if V::IS_INTEGER { "integer overflow" } else { "overflow error" }),
            },
            EPrimitiveValue::String(value) => {
                *v = V::find_value(value)?;
                return Ok(());
            }
            _ => return throw_incompatible_value(),
        };
        if !V::IS_INTEGER && V::find_name(value).is_none() {
            crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type: {value}"));
        }
        *v = value;
        Ok(())
    }
}

impl<T, C: AsnCodec<T>> AsnCodec<Box<T>> for Boxed<C> {
    const TYPE: CTypeInfo = C::TYPE;
    fn read<I: CObjectIStream>(i: &mut I) -> Result<Box<T>, CException> {
        Ok(Box::new(C::read(i)?))
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &Box<T>) -> Result<(), CException> {
        C::write(o, v)
    }
    fn find_field(field: &[u8]) -> bool {
        C::find_field(field)
    }
    fn set_field(v: &mut Box<T>, field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        C::set_field(v, field, value)
    }
    fn iterate(v: &mut Box<T>, f: &mut dyn FnMut(&mut dyn Any)) {
        C::iterate(v, f);
    }
}

impl<T: Clone, C: AsnCodec<T>> AsnCodec<std::sync::Arc<T>> for Shared<C> {
    const TYPE: CTypeInfo = C::TYPE;
    fn read<I: CObjectIStream>(i: &mut I) -> Result<std::sync::Arc<T>, CException> {
        Ok(std::sync::Arc::new(C::read(i)?))
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &std::sync::Arc<T>) -> Result<(), CException> {
        C::write(o, v)
    }
    fn find_field(field: &[u8]) -> bool {
        C::find_field(field)
    }
    fn set_field(v: &mut std::sync::Arc<T>, field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        C::set_field(std::sync::Arc::make_mut(v), field, value)
    }
    fn iterate(v: &mut std::sync::Arc<T>, f: &mut dyn FnMut(&mut dyn Any)) {
        C::iterate(std::sync::Arc::make_mut(v), f);
    }
}

macro_rules! DEFINE_CONTAINER_CODEC {
    ($c:ident, $random:literal) => {
        impl<T: Default, C: AsnCodec<T>> AsnCodec<Vec<T>> for $c<C> {
            const TYPE: CTypeInfo = CTypeInfo::container(&C::TYPE);
            fn read<I: CObjectIStream>(i: &mut I) -> Result<Vec<T>, CException> {
                let mut v = Vec::new();
                i.begin_container($random, &C::TYPE).map_err(|e| e.frame(frames::eFrameArray))?;
                let mut read_elements = || {
                    while i.begin_container_element(&C::TYPE)? {
                        if C::POINTER_ELEMENTS && i.is_null_pointer()? {
                            return Err(i.throw_error(CSerialException::eFormatError, "object expected".into()));
                        }
                        v.push(C::read(i)?);
                        i.end_container_element(&C::TYPE)?;
                    }
                    Ok(())
                };
                read_elements().map_err(|e| e.frame(frames::eFrameArrayElement(C::TYPE.will_have_name())).frame(frames::eFrameArray))?;
                i.end_container(&C::TYPE).map_err(|e| e.frame(frames::eFrameArray))?;
                Ok(v)
            }
            fn write<O: CObjectOStream>(o: &mut O, v: &Vec<T>) -> Result<(), CException> {
                o.begin_container($random);
                for x in v {
                    o.begin_container_element(&C::TYPE);
                    C::write(o, x)?;
                    o.end_container_element(&C::TYPE);
                }
                o.end_container();
                Ok(())
            }
            fn find_field(field: &[u8]) -> bool {
                C::find_field(field)
            }
            /// always of a new element
            fn set_field(v: &mut Vec<T>, field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
                let mut element = T::default();
                C::set_field(&mut element, field, value)?;
                v.push(element);
                Ok(())
            }
            fn iterate(v: &mut Vec<T>, f: &mut dyn FnMut(&mut dyn Any)) {
                v.iter_mut().for_each(|x| C::iterate(x, f));
            }
        }
    };
}
DEFINE_CONTAINER_CODEC!(SeqOf, false);
DEFINE_CONTAINER_CODEC!(SetOf, true);

/// `set<T>`: sorted, each value once.
impl<T: Ord + Default, C: AsnCodec<T>> AsnCodec<BTreeSet<T>> for SetOf<C> {
    const TYPE: CTypeInfo = CTypeInfo::container(&C::TYPE);
    fn read<I: CObjectIStream>(i: &mut I) -> Result<BTreeSet<T>, CException> {
        Ok(<SetOf<C> as AsnCodec<Vec<T>>>::read(i)?.into_iter().collect())
    }
    fn write<O: CObjectOStream>(o: &mut O, v: &BTreeSet<T>) -> Result<(), CException> {
        o.begin_container(true);
        for x in v {
            o.begin_container_element(&C::TYPE);
            C::write(o, x)?;
            o.end_container_element(&C::TYPE);
        }
        o.end_container();
        Ok(())
    }
    fn find_field(field: &[u8]) -> bool {
        C::find_field(field)
    }
    fn set_field(v: &mut BTreeSet<T>, field: &[u8], value: EPrimitiveValue) -> Result<(), CException> {
        let mut element = T::default();
        C::set_field(&mut element, field, value)?;
        v.insert(element);
        Ok(())
    }
    fn iterate(v: &mut BTreeSet<T>, f: &mut dyn FnMut(&mut dyn Any)) {
        *v = std::mem::take(v)
            .into_iter()
            .map(|mut x| {
                C::iterate(&mut x, f);
                x
            })
            .collect();
    }
}
