/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_vecxd_data - abstract class of a set of 2D/3D vectors.
 */

#ifndef __ZEO_VECXD_DATA_H__
#define __ZEO_VECXD_DATA_H__

/* NOTE: never include this header file in user programs. */

/* ********************************************************** */
/* commonized class of a set of 2D/3D vectors.
 * ********************************************************** */

#define ZEO_VECXD_DATA_METHOD_DEF_STRUCT(XD) \
  ZDECL_STRUCT( zVec##XD##Data ); \
  ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVec##XD##DataMethod ){ \
    void (* destroy)(zVec##XD##Data *); \
    int (* size)(zVec##XD##Data *); \
    int (* capacity)(zVec##XD##Data *); \
    bool (* is_empty)(zVec##XD##Data *); \
    bool (* add)(zVec##XD##Data *, const zVec##XD *); \
    void (* rewind)(zVec##XD##Data *); \
    zVec##XD *(* peek)(zVec##XD##Data *); \
    zVec##XD *(* fetch)(zVec##XD##Data *); \
  }

#define ZEO_VECXD_DATA_DEF_UNION_MEMBER(XD) \
  zVec##XD##Array *array; \
  zVec##XD##List *list; \
  zVec##XD##AddrList *addrlist; \
  const zVec##XD##Array *array_ref; \
  const zVec##XD##List *list_ref; \
  const zVec##XD##AddrList *addrlist_ref

#define ZEO_VECXD_DATA_DEF_POINTER_MEMBER(XD) \
  int i; \
  zVec##XD##ListCell *cp; \
  zVec##XD##AddrListCell *ap

#ifdef __cplusplus
#define ZEO_VECXD_DATA_DEF_PROPERTY(XD) \
  union __vec##XD##data { \
    ZEO_VECXD_DATA_DEF_UNION_MEMBER( XD ); \
    __vec##XD##data(){ this->array = NULL; } \
  } data; \
  union __vec##XD##data_pointer{ \
    ZEO_VECXD_DATA_DEF_POINTER_MEMBER( XD ); \
    __vec##XD##data_pointer(){ this->i = 0; } \
  } pointer; \
  const zVec##XD##DataMethod *method;
/* C++ methods common to 2D/3D */
#define ZEO_VECXD_DATA_DEF_CLASS_METHOD(XD) \
  zVec##XD##Data(); \
  zVec##XD##Data(int capacity); \
  zVec##XD##Data(zVec##XD *vec, int capacity); \
  zVec##XD##Data(const zVec##XD##Array *array); \
  zVec##XD##Data(const zVec##XD##List *list); \
  zVec##XD##Data(const zVec##XD##AddrList *addrlist); \
  zVec##XD##Data(const zVec##XD##Data &) = delete; \
  zVec##XD##Data(zVec##XD##Data &&src) noexcept; \
  zVec##XD##Data &operator=(const zVec##XD##Data &) = delete; \
  ~zVec##XD##Data(); \
  void destroy(){ this->method->destroy( this ); } \
  int size(){ return this->method->size( this ); } \
  int capacity(){ return this->method->capacity( this ); } \
  bool isEmpty(){ return this->method->is_empty( this ); } \
  bool add(const zVec##XD *v){ return this->method->add( this, v ); } \
  bool add(const zVec##XD &v){ return add( &v ); } \
  void rewind(){ this->method->rewind( this ); } \
  zVec##XD *peek(){ return this->method->peek( this ); } \
  zVec##XD *fetch(){ return this->method->fetch( this ); } \
  zVec##XD##Data *initArray(int capacity); \
  zVec##XD##Data *initList(); \
  zVec##XD##Data *initAddrList(); \
  zVec##XD##Data *assignArrayDirect(zVec##XD *vec, int capacity); \
  zVec##XD##Data *assignArray(const zVec##XD##Array *array); \
  zVec##XD##Data *assignList(const zVec##XD##List *list); \
  zVec##XD##Data *assignAddrList(const zVec##XD##AddrList *addrlist); \
  bool toAddrList(zVec##XD##AddrList *addrlist); \
  zVec##XD *find(const zVec##XD *point); \
  zVec##XD *find(const zVec##XD &point){ return find( &point ); } \
  bool xform(const zFrame##XD *frame, double scale, zVec##XD##Data *dest); \
  bool xform(const zFrame##XD &frame, double scale, zVec##XD##Data *dest){ return xform( &frame, scale, dest ); } \
  double nearestNeighbor(const zVec##XD *point, zVec##XD **nn); \
  double nearestNeighbor(const zVec##XD &point, zVec##XD **nn){ return nearestNeighbor( &point, nn ); } \
  const zVec##XD *nearestNeighbor(const zVec##XD *point){ zVec##XD *nn; nearestNeighbor( point, &nn ); return nn; } \
  const zVec##XD *nearestNeighbor(const zVec##XD &point){ return nearestNeighbor( &point ); } \
  zVec##XD##Data *vicinity(const zVec##XD *point, double radius, zVec##XD##Data *vicinity); \
  zVec##XD##Data *vicinity(const zVec##XD &point, double radius, zVec##XD##Data *vicinitydata){ return vicinity( &point, radius, vicinitydata ); } \
  const zVec##XD *supportMap(const zVec##XD *direction); \
  const zVec##XD *supportMap(const zVec##XD &direction){ return supportMap( &direction ); } \
  void fprint(FILE *fp = stdout); \
  void valueFPrint(FILE *fp = stdout);
#else
#define ZEO_VECXD_DATA_DEF_PROPERTY(XD) \
  union{ \
    ZEO_VECXD_DATA_DEF_UNION_MEMBER( XD ); \
  } data; \
  union{ \
    ZEO_VECXD_DATA_DEF_POINTER_MEMBER( XD ); \
  } pointer; \
  const zVec##XD##DataMethod *method;
#endif /* __cplusplus */

#define zVecXDDataDestroy(data)  (data)->method->destroy( data )
#define zVecXDDataSize(data)     (data)->method->size( data )
#define zVecXDDataCapacity(data) (data)->method->capacity( data )
#define zVecXDDataIsEmpty(data)  (data)->method->is_empty( data )
#define zVecXDDataAdd(data,v)    (data)->method->add( data, v )
#define zVecXDDataRewind(data)   (data)->method->rewind( data )
#define zVecXDDataPeek(data)     (data)->method->peek( data )
#define zVecXDDataFetch(data)    (data)->method->fetch( data )

/* methods for individual dataset representations */

#define _ZEO_VECXD_DATA_DEF_STATIC_METHOD(XD) \
  static void _zVec##XD##DataDummyDestroy(zVec##XD##Data *data){} \
  static int _zVec##XD##DataDummySize(zVec##XD##Data *data){ return 0; } \
  static int _zVec##XD##DataDummyCapacity(zVec##XD##Data *data){ return 0; } \
  static bool _zVec##XD##DataDummyIsEmpty(zVec##XD##Data *data){ return true; } \
  static bool _zVec##XD##DataDummyAdd(zVec##XD##Data *data, const zVec##XD *vec){ return false; } \
  static void _zVec##XD##DataDummyRewind(zVec##XD##Data *data){} \
  static zVec##XD *_zVec##XD##DataDummyPeek(zVec##XD##Data *data){ return NULL; } \
  static zVec##XD *_zVec##XD##DataDummyFetch(zVec##XD##Data *data){ return NULL; } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_dummy = { \
    _zVec##XD##DataDummyDestroy, \
    _zVec##XD##DataDummySize, \
    _zVec##XD##DataDummyCapacity, \
    _zVec##XD##DataDummyIsEmpty, \
    _zVec##XD##DataDummyAdd, \
    _zVec##XD##DataDummyRewind, \
    _zVec##XD##DataDummyPeek, \
    _zVec##XD##DataDummyFetch \
  }; \
  \
  static void _zVec##XD##DataArrayDestroy(zVec##XD##Data *data){ \
    zVec##XD##ArrayFree( data->data.array ); \
    zFree( data->data.array ); \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataArraySize(zVec##XD##Data *data){ return zArraySize(data->data.array); } \
  static int  _zVec##XD##DataArrayCapacity(zVec##XD##Data *data){ return zArrayCapacity( data->data.array ); } \
  static bool _zVec##XD##DataArrayIsEmpty(zVec##XD##Data *data){ return zArraySize(data->data.array) == 0; } \
  static bool _zVec##XD##DataArrayAdd(zVec##XD##Data *data, const zVec##XD *vec){ \
    int size; \
    if( ( size = zArraySize(data->data.array) ) >= zArrayCapacity(data->data.array) ) return false; \
    zVec##XD##Copy( vec, zArrayElemNC(data->data.array,size) ); \
    zArrayResize( data->data.array, size + 1 ); \
    return true; \
  } \
  static void _zVec##XD##DataArrayRewind(zVec##XD##Data *data){ data->pointer.i = 0; } \
  static zVec##XD *_zVec##XD##DataArrayPeek(zVec##XD##Data *data){ \
    if( data->pointer.i >= zArraySize(data->data.array) ) return NULL; \
    return zArrayElemNC(data->data.array,data->pointer.i); \
  } \
  static zVec##XD *_zVec##XD##DataArrayFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataArrayPeek( data ) ) ) \
      data->pointer.i++; \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_array = { \
    _zVec##XD##DataArrayDestroy, \
    _zVec##XD##DataArraySize, \
    _zVec##XD##DataArrayCapacity, \
    _zVec##XD##DataArrayIsEmpty, \
    _zVec##XD##DataArrayAdd, \
    _zVec##XD##DataArrayRewind, \
    _zVec##XD##DataArrayPeek, \
    _zVec##XD##DataArrayFetch \
  }; \
  \
  static void _zVec##XD##DataArrayDirectDestroy(zVec##XD##Data *data){ \
    zArrayFree( data->data.array ); \
    zFree( data->data.array ); \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_array_direct = { \
    _zVec##XD##DataArrayDirectDestroy, \
    _zVec##XD##DataArraySize, \
    _zVec##XD##DataArrayCapacity, \
    _zVec##XD##DataArrayIsEmpty, \
    _zVec##XD##DataDummyAdd, \
    _zVec##XD##DataArrayRewind, \
    _zVec##XD##DataArrayPeek, \
    _zVec##XD##DataArrayFetch \
  }; \
  \
  static void _zVec##XD##DataListDestroy(zVec##XD##Data *data){ \
    zVec##XD##ListDestroy( data->data.list ); \
    zFree( data->data.list ); \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataListSize(zVec##XD##Data *data){ return zListSize( data->data.list ); } \
  static int  _zVec##XD##DataListCapacity(zVec##XD##Data *data){ return INT_MAX; } \
  static bool _zVec##XD##DataListIsEmpty(zVec##XD##Data *data){ return zListIsEmpty( data->data.list ); } \
  static bool _zVec##XD##DataListAdd(zVec##XD##Data *data, const zVec##XD *vec){ return zVec##XD##ListAdd( data->data.list, vec ) ? true: false; } \
  static void _zVec##XD##DataListRewind(zVec##XD##Data *data){ data->pointer.cp = zListTail(data->data.list); } \
  static zVec##XD *_zVec##XD##DataListPeek(zVec##XD##Data *data){ \
    if( data->pointer.cp == zListRoot(data->data.list) ) return NULL; \
    return &data->pointer.cp->data; \
  } \
  static zVec##XD *_zVec##XD##DataListFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataListPeek( data ) ) ) \
      data->pointer.cp = zListCellNext(data->pointer.cp); \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_list = { \
    _zVec##XD##DataListDestroy, \
    _zVec##XD##DataListSize, \
    _zVec##XD##DataListCapacity, \
    _zVec##XD##DataListIsEmpty, \
    _zVec##XD##DataListAdd, \
    _zVec##XD##DataListRewind, \
    _zVec##XD##DataListPeek, \
    _zVec##XD##DataListFetch \
  }; \
  \
  static void _zVec##XD##DataAddrListDestroy(zVec##XD##Data *data){ \
    zVec##XD##AddrListDestroy( data->data.addrlist ); \
    zFree( data->data.addrlist ); \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataAddrListSize(zVec##XD##Data *data){ return zListSize( data->data.addrlist ); } \
  static int  _zVec##XD##DataAddrListCapacity(zVec##XD##Data *data){ return INT_MAX; } \
  static bool _zVec##XD##DataAddrListIsEmpty(zVec##XD##Data *data){ return zListIsEmpty( data->data.addrlist ); } \
  static bool _zVec##XD##DataAddrListAdd(zVec##XD##Data *data, const zVec##XD *vec){ return zVec##XD##AddrListAdd( data->data.addrlist, vec ) ? true: false; } \
  static void _zVec##XD##DataAddrListRewind(zVec##XD##Data *data){ data->pointer.ap = zListTail(data->data.addrlist); } \
  static zVec##XD *_zVec##XD##DataAddrListPeek(zVec##XD##Data *data){ \
    if( data->pointer.ap == zListRoot(data->data.addrlist) ) return NULL; \
    return data->pointer.ap->data; \
  } \
  static zVec##XD *_zVec##XD##DataAddrListFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataAddrListPeek( data ) ) ) \
      data->pointer.ap = zListCellNext(data->pointer.ap); \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_addrlist = { \
    _zVec##XD##DataAddrListDestroy, \
    _zVec##XD##DataAddrListSize, \
    _zVec##XD##DataAddrListCapacity, \
    _zVec##XD##DataAddrListIsEmpty, \
    _zVec##XD##DataAddrListAdd, \
    _zVec##XD##DataAddrListRewind, \
    _zVec##XD##DataAddrListPeek, \
    _zVec##XD##DataAddrListFetch \
  }; \
  \
  static void _zVec##XD##DataArrayPtrDestroy(zVec##XD##Data *data){ \
    data->data.array_ref = NULL; \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataArrayPtrSize(zVec##XD##Data *data){ return zArraySize( data->data.array_ref ); } \
  static int  _zVec##XD##DataArrayPtrCapacity(zVec##XD##Data *data){ return zArrayCapacity( data->data.array_ref ); } \
  static bool _zVec##XD##DataArrayPtrIsEmpty(zVec##XD##Data *data){ return zArraySize( data->data.array_ref ) == 0; } \
  static zVec##XD *_zVec##XD##DataArrayPtrPeek(zVec##XD##Data *data){ \
    if( data->pointer.i >= zArraySize(data->data.array_ref) ) return NULL; \
    return zArrayElemNC(data->data.array_ref,data->pointer.i); \
  } \
  static zVec##XD *_zVec##XD##DataArrayPtrFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataArrayPtrPeek( data ) ) ) \
      data->pointer.i++; \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_array_ptr = { \
    _zVec##XD##DataArrayPtrDestroy, \
    _zVec##XD##DataArrayPtrSize, \
    _zVec##XD##DataArrayPtrCapacity, \
    _zVec##XD##DataArrayPtrIsEmpty, \
    _zVec##XD##DataDummyAdd, \
    _zVec##XD##DataArrayRewind, \
    _zVec##XD##DataArrayPtrPeek, \
    _zVec##XD##DataArrayPtrFetch \
  }; \
  \
  static void _zVec##XD##DataListPtrDestroy(zVec##XD##Data *data){ \
    data->data.list_ref = NULL; \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataListPtrSize(zVec##XD##Data *data){ return zListSize( data->data.list_ref ); } \
  static int  _zVec##XD##DataListPtrCapacity(zVec##XD##Data *data){ return INT_MAX; } \
  static bool _zVec##XD##DataListPtrIsEmpty(zVec##XD##Data *data){ return zListIsEmpty( data->data.list_ref ); } \
  static void _zVec##XD##DataListPtrRewind(zVec##XD##Data *data){ data->pointer.cp = zListTail(data->data.list_ref); } \
  static zVec##XD *_zVec##XD##DataListPtrPeek(zVec##XD##Data *data){ \
    if( data->pointer.cp == zListRoot(data->data.list_ref) ) return NULL; \
    return &data->pointer.cp->data; \
  } \
  static zVec##XD *_zVec##XD##DataListPtrFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataListPtrPeek( data ) ) ) \
      data->pointer.cp = zListCellNext(data->pointer.cp); \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_list_ptr = { \
    _zVec##XD##DataListPtrDestroy, \
    _zVec##XD##DataListPtrSize, \
    _zVec##XD##DataListPtrCapacity, \
    _zVec##XD##DataListPtrIsEmpty, \
    _zVec##XD##DataDummyAdd, \
    _zVec##XD##DataListPtrRewind, \
    _zVec##XD##DataListPtrPeek, \
    _zVec##XD##DataListPtrFetch \
  }; \
  \
  static void _zVec##XD##DataAddrListPtrDestroy(zVec##XD##Data *data){ \
    data->data.addrlist_ref = NULL; \
    data->method = &zeo_vec##XD##_data_method_dummy; \
  } \
  static int  _zVec##XD##DataAddrListPtrSize(zVec##XD##Data *data){ return zListSize( data->data.addrlist_ref ); } \
  static int  _zVec##XD##DataAddrListPtrCapacity(zVec##XD##Data *data){ return INT_MAX; } \
  static bool _zVec##XD##DataAddrListPtrIsEmpty(zVec##XD##Data *data){ return zListIsEmpty( data->data.addrlist_ref ); } \
  static void _zVec##XD##DataAddrListPtrRewind(zVec##XD##Data *data){ data->pointer.ap = zListTail(data->data.addrlist_ref); } \
  static zVec##XD *_zVec##XD##DataAddrListPtrPeek(zVec##XD##Data *data){ \
    if( data->pointer.ap == zListRoot(data->data.addrlist_ref) ) return NULL; \
    return data->pointer.ap->data; \
  } \
  static zVec##XD *_zVec##XD##DataAddrListPtrFetch(zVec##XD##Data *data){ \
    zVec##XD *ret; \
    if( ( ret = _zVec##XD##DataAddrListPtrPeek( data ) ) ) \
      data->pointer.ap = zListCellNext(data->pointer.ap); \
    return ret; \
  } \
  static const zVec##XD##DataMethod zeo_vec##XD##_data_method_addrlist_ptr = { \
    _zVec##XD##DataAddrListPtrDestroy, \
    _zVec##XD##DataAddrListPtrSize, \
    _zVec##XD##DataAddrListPtrCapacity, \
    _zVec##XD##DataAddrListPtrIsEmpty, \
    _zVec##XD##DataDummyAdd, \
    _zVec##XD##DataAddrListPtrRewind, \
    _zVec##XD##DataAddrListPtrPeek, \
    _zVec##XD##DataAddrListPtrFetch \
  };

/* initialize 2D/3D vector data as an array. */
#define ZEO_VECXD_DATA_INIT_ARRAY_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataInitArray(zVec##XD##Data *data, int capacity)
#define ZEO_VECXD_DATA_INIT_ARRAY(XD) \
  ZEO_VECXD_DATA_INIT_ARRAY_PROTOTYPE( XD ){ \
    if( !( data->data.array = zAlloc( zVec##XD##Array, 1 ) ) ){ \
      ZALLOCERROR(); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    zVec##XD##ArrayAlloc( data->data.array, capacity ); \
    if( zArraySize(data->data.array) != capacity ){ \
      zFree( data->data.array ); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    data->method = &zeo_vec##XD##_data_method_array; \
    zVec##XD##DataRewind( data ); \
    zArrayResize( data->data.array, 0 ); \
    return data; \
  }

/* initialize 2D/3D vector data as a list. */
#define ZEO_VECXD_DATA_INIT_LIST_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataInitList(zVec##XD##Data *data)
#define ZEO_VECXD_DATA_INIT_LIST(XD) \
  ZEO_VECXD_DATA_INIT_LIST_PROTOTYPE( XD ){ \
    if( !( data->data.list = zAlloc( zVec##XD##List, 1 ) ) ){ \
      ZALLOCERROR(); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    zListInit( data->data.list ); \
    data->method = &zeo_vec##XD##_data_method_list; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* initialize 2D/3D vector data as a list of addresses. */
#define ZEO_VECXD_DATA_INIT_ADDRLIST_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataInitAddrList(zVec##XD##Data *data)
#define ZEO_VECXD_DATA_INIT_ADDRLIST(XD) \
  ZEO_VECXD_DATA_INIT_ADDRLIST_PROTOTYPE( XD ){ \
    if( !( data->data.addrlist = zAlloc( zVec##XD##AddrList, 1 ) ) ){ \
      ZALLOCERROR(); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    zListInit( data->data.addrlist ); \
    data->method = &zeo_vec##XD##_data_method_addrlist; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* directly assign an array to 2D/3D vector data. */
#define ZEO_VECXD_DATA_ASSIGN_ARRAY_DIRECT_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataAssignArrayDirect(zVec##XD##Data *data, zVec##XD *vec, int capacity)
#define ZEO_VECXD_DATA_ASSIGN_ARRAY_DIRECT(XD) \
  ZEO_VECXD_DATA_ASSIGN_ARRAY_DIRECT_PROTOTYPE( XD ){ \
    if( !vec || capacity <= 0 ){ \
      ZRUNERROR( ZEO_ERR_NULLPOINTERASSIGNED, "vector array" ); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    if( !( data->data.array = zAlloc( zVec##XD##Array, 1 ) ) ){ \
      ZALLOCERROR(); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    zArrayAssign( data->data.array, capacity, vec ); \
    data->method = &zeo_vec##XD##_data_method_array_direct; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* assign an array to 2D/3D vector data. */
#define ZEO_VECXD_DATA_ASSIGN_ARRAY_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataAssignArray(zVec##XD##Data *data, const zVec##XD##Array *array)
#define ZEO_VECXD_DATA_ASSIGN_ARRAY(XD) \
  ZEO_VECXD_DATA_ASSIGN_ARRAY_PROTOTYPE( XD ){ \
    if( !( data->data.array_ref = array ) ){ \
      ZRUNERROR( ZEO_ERR_NULLPOINTERASSIGNED, "array" ); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    data->method = &zeo_vec##XD##_data_method_array_ptr; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* assign a list to 2D/3D vector data. */
#define ZEO_VECXD_DATA_ASSIGN_LIST_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataAssignList(zVec##XD##Data *data, const zVec##XD##List *list)
#define ZEO_VECXD_DATA_ASSIGN_LIST(XD) \
  ZEO_VECXD_DATA_ASSIGN_LIST_PROTOTYPE( XD ){ \
    if( !( data->data.list_ref = list ) ){ \
      ZRUNERROR( ZEO_ERR_NULLPOINTERASSIGNED, "list" ); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    data->method = &zeo_vec##XD##_data_method_list_ptr; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* assign a list of addresses of 2D/3D vector data. */
#define ZEO_VECXD_DATA_ASSIGN_ADDRLIST_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataAssignAddrList(zVec##XD##Data *data, const zVec##XD##AddrList *list)
#define ZEO_VECXD_DATA_ASSIGN_ADDRLIST(XD) \
  ZEO_VECXD_DATA_ASSIGN_ADDRLIST_PROTOTYPE( XD ){ \
    if( !( data->data.addrlist_ref = list ) ){ \
      ZRUNERROR( ZEO_ERR_NULLPOINTERASSIGNED, "address list" ); \
      data->method = &zeo_vec##XD##_data_method_dummy; \
      return NULL; \
    } \
    data->method = &zeo_vec##XD##_data_method_addrlist_ptr; \
    zVec##XD##DataRewind( data ); \
    return data; \
  }

/* create a list of addresses of 2D/3D vectors of data. */
#define ZEO_VECXD_DATA_TO_ADDRLIST_PROTOTYPE(XD) \
  bool zVec##XD##DataToAddrList(zVec##XD##Data *data, zVec##XD##AddrList *addrlist)
#define ZEO_VECXD_DATA_TO_ADDRLIST(XD) \
  ZEO_VECXD_DATA_TO_ADDRLIST_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    zListInit( addrlist ); \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ){ \
      if( !zVec##XD##AddrListAdd( addrlist, v ) ){ \
        zVec##XD##AddrListDestroy( addrlist ); \
        return false; \
      } \
    } \
    return true; \
  }

/* find an identical vector in a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_FIND_PROTOTYPE(XD) \
  zVec##XD *zVec##XD##DataFind(zVec##XD##Data *data, const zVec##XD *point)
#define ZEO_VECXD_DATA_FIND(XD) \
  ZEO_VECXD_DATA_FIND_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ) \
      if( zVec##XD##Equal( point, v ) ) return v; \
    return NULL; \
  }

/* transform points in a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_XFORM_PROTOTYPE(XD) \
  bool zVec##XD##DataXform(zVec##XD##Data *src, const zFrame##XD *frame, double scale, zVec##XD##Data *dest)
#define ZEO_VECXD_DATA_XFORM(XD) \
  ZEO_VECXD_DATA_XFORM_PROTOTYPE( XD ){ \
    zVec##XD *v, p; \
    zVec##XD##DataInitList( dest ); \
    zVec##XD##DataRewind( src ); \
    while( ( v = zVec##XD##DataFetch( src ) ) ){ \
      zXform##XD( frame, v, &p ); \
      zVec##XD##MulDRC( &p, scale ); \
      if( !zVec##XD##DataAdd( dest, &p ) ) return false; \
    }\
    return true; \
  }

/* a naive algorithm to find the nearest neighbor in a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_NN_PROTOTYPE(XD) \
  double zVec##XD##DataNN(zVec##XD##Data *data, const zVec##XD *point, zVec##XD **nn)
#define ZEO_VECXD_DATA_NN(XD) \
  ZEO_VECXD_DATA_NN_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    double d, dmin = HUGE_VAL; \
    zVec##XD nn_tmp, *nnp_tmp; \
    if( !nn ){ \
      nnp_tmp = &nn_tmp; \
      nn = &nnp_tmp; \
    } \
    if( zVec##XD##DataIsEmpty( data ) ){ \
      ZRUNERROR( ZEO_ERR_EMPTYSET ); \
      *nn = NULL; \
      return HUGE_VAL; \
    } \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ){ \
      if( ( d = zVec##XD##SqrDist( v, point ) ) < dmin ){ \
        dmin = d; \
        *nn = v; \
      } \
    } \
    return sqrt( dmin ); \
  }

/* a naive algorithm to find vicinity of a point in a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_VICINITY_PROTOTYPE(XD) \
  zVec##XD##Data *zVec##XD##DataVicinity(zVec##XD##Data *data, const zVec##XD *point, double radius, zVec##XD##Data *vicinity)
#define ZEO_VECXD_DATA_VICINITY(XD) \
  ZEO_VECXD_DATA_VICINITY_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    double r2; \
    r2 = _zSqr( radius ); \
    zVec##XD##DataInitAddrList( vicinity ); \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ){ \
      if( zVec##XD##SqrDist( v, point ) < r2 ) zVec##XD##DataAdd( vicinity, v ); \
    } \
    return vicinity; \
  }

/* support map of a set of 2D/3D points with respect to a direction vector. */
#define ZEO_VECXD_DATA_SUPPORTMAP_PROTOTYPE(XD) \
  const zVec##XD *zVec##XD##DataSupportMap(zVec##XD##Data *data, const zVec##XD *direction)
#define ZEO_VECXD_DATA_SUPPORTMAP(XD) \
  ZEO_VECXD_DATA_SUPPORTMAP_PROTOTYPE( XD ){ \
    const zVec##XD *sp; \
    zVec##XD *v; \
    double d, d_max; \
    if( zVec##XD##DataIsEmpty( data ) ){ \
      ZRUNERROR( ZEO_ERR_EMPTYSET ); \
      return NULL; \
    } \
    zVec##XD##DataRewind( data ); \
    sp = zVec##XD##DataFetch( data ); \
    d_max = zVec##XD##InnerProd( sp, direction ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ){ \
      if( ( d = zVec##XD##InnerProd( v, direction ) ) > d_max ){ \
        sp = v; \
        d_max = d; \
      } \
    } \
    return sp; \
  }

/* print out a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_FPRINT_PROTOTYPE(XD) \
  void zVec##XD##DataFPrint(FILE *fp, zVec##XD##Data *data)
#define ZEO_VECXD_DATA_FPRINT(XD) \
  ZEO_VECXD_DATA_FPRINT_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ) \
      zVec##XD##FPrint( fp, v ); \
  }

#define zVecXDDataPrint(XD,data) zVec##XD##DataFPrint( stdout, data )

/* print out values of a set of 2D/3D vectors. */
#define ZEO_VECXD_DATA_VALUE_FPRINT_PROTOTYPE(XD) \
  void zVec##XD##DataValueFPrint(FILE *fp, zVec##XD##Data *data)
#define ZEO_VECXD_DATA_VALUE_FPRINT(XD) \
  ZEO_VECXD_DATA_VALUE_FPRINT_PROTOTYPE( XD ){ \
    zVec##XD *v; \
    zVec##XD##DataRewind( data ); \
    while( ( v = zVec##XD##DataFetch( data ) ) ) \
      zVec##XD##ValueNLFPrint( fp, v ); \
  }

#define zVecXDDataValuePrint(XD,data) zVec##XD##DataValueFPrint( stdout, data )

#ifdef __cplusplus
#define ZEO_VECXD_DATA_DEF_STATIC_METHOD(XD) \
  __BEGIN_DECLS \
  _ZEO_VECXD_DATA_DEF_STATIC_METHOD(XD) \
  __END_DECLS \
  zVec##XD##Data::zVec##XD##Data(){ this->method = &zeo_vec##XD##_data_method_dummy; } \
  zVec##XD##Data::zVec##XD##Data(int capacity){ zVec##XD##DataInitArray( this, capacity ); } \
  zVec##XD##Data::zVec##XD##Data(zVec##XD *vec, int capacity){ zVec##XD##DataAssignArrayDirect( this, vec, capacity ); } \
  zVec##XD##Data::zVec##XD##Data(const zVec##XD##Array *array){ zVec##XD##DataAssignArray( this, array ); } \
  zVec##XD##Data::zVec##XD##Data(const zVec##XD##List *list){ zVec##XD##DataAssignList( this, list ); } \
  zVec##XD##Data::zVec##XD##Data(const zVec##XD##AddrList *addrlist){ zVec##XD##DataAssignAddrList( this, addrlist ); } \
  zVec##XD##Data::zVec##XD##Data(zVec##XD##Data &&src) noexcept : data(src.data), pointer(src.pointer), method(src.method) { \
    src.data.array = NULL; \
    src.method = &zeo_vec##XD##_data_method_dummy; \
  } \
  zVec##XD##Data::~zVec##XD##Data(){ this->destroy(); } \
  zVec##XD##Data *zVec##XD##Data::initArray(int capacity){ this->destroy(); return zVec##XD##DataInitArray( this, capacity ); } \
  zVec##XD##Data *zVec##XD##Data::initList(){ this->destroy(); return zVec##XD##DataInitList( this ); } \
  zVec##XD##Data *zVec##XD##Data::initAddrList(){ this->destroy(); return zVec##XD##DataInitAddrList( this ); } \
  zVec##XD##Data *zVec##XD##Data::assignArrayDirect(zVec##XD *vec, int capacity){ this->destroy(); return zVec##XD##DataAssignArrayDirect( this, vec, capacity ); } \
  zVec##XD##Data *zVec##XD##Data::assignArray(const zVec##XD##Array *array){ this->destroy(); return zVec##XD##DataAssignArray( this, array ); } \
  zVec##XD##Data *zVec##XD##Data::assignList(const zVec##XD##List *list){ this->destroy(); return zVec##XD##DataAssignList( this, list ); } \
  zVec##XD##Data *zVec##XD##Data::assignAddrList(const zVec##XD##AddrList *list){ this->destroy(); return zVec##XD##DataAssignAddrList( this, list ); } \
  bool zVec##XD##Data::toAddrList(zVec##XD##AddrList *addrlist){ zVec##XD##AddrListDestroy( addrlist ); return zVec##XD##DataToAddrList( this, addrlist ); } \
  zVec##XD *zVec##XD##Data::find(const zVec##XD *point){ return zVec##XD##DataFind( this, point ); } \
  bool zVec##XD##Data::xform(const zFrame##XD *frame, double scale, zVec##XD##Data *dest){ dest->destroy(); return zVec##XD##DataXform( this, frame, scale, dest ); } \
  double zVec##XD##Data::nearestNeighbor(const zVec##XD *point, zVec##XD **nn){ return zVec##XD##DataNN( this, point, nn ); } \
  zVec##XD##Data *zVec##XD##Data::vicinity(const zVec##XD *point, double radius, zVec##XD##Data *vicinity){ vicinity->destroy(); return zVec##XD##DataVicinity( this, point, radius, vicinity ); } \
  const zVec##XD *zVec##XD##Data::supportMap(const zVec##XD *direction){ return zVec##XD##DataSupportMap( this, direction ); } \
  void zVec##XD##Data::fprint(FILE *fp){ zVec##XD##DataFPrint( fp, this ); } \
  void zVec##XD##Data::valueFPrint(FILE *fp){ zVec##XD##DataValueFPrint( fp, this ); }
#else
#define ZEO_VECXD_DATA_DEF_STATIC_METHOD(XD) _ZEO_VECXD_DATA_DEF_STATIC_METHOD(XD)
#endif /* __cplusplus */

#endif /* __ZEO_VECXD_DATA_H__ */
