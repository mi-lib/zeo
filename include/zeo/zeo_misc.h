/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_misc - miscellanies.
 */

#ifndef __ZEO_MISC_H__
#define __ZEO_MISC_H__

#include <zm/zm.h>

#include <zeo/zeo_export.h>
#include <zeo/zeo_errmsg.h>

__BEGIN_DECLS

/*! \brief axis identifiers */
typedef int8_t zAxis;
enum{
  zAxisInvalid=-1, zX=0, zY, zZ, zXA, zYA, zZA,
};

/*! \brief convert a string to an axis.
 *
 * zAxisStr() returns a string for the name of \a axis.
 * zAxisFromStr() returns an axis identifier for a string \a str.
 * The correspondence between strings and axis identifiers are as follows:
 *  zX   <-> "x"
 *  zY   <-> "y"
 *  zZ   <-> "z"
 *  zXA  <-> "tilt"
 *  zYA  <-> "elev"
 *  zZA  <-> "azim"
 * \return
 * zAxisStr() returns a pointer to the string which expresses
 * the name of \a axis.
 * zAxisFromStr() returns the corresponding axis identifier.
 */
__ZEO_EXPORT char *zAxisStr(zAxis axis);
__ZEO_EXPORT zAxis zAxisFromStr(const char *str);

/*! \brief direction identifiers */
typedef int8_t zDir;
enum{
  ZEO_DIR_NONE=0, ZEO_DIR_RIGHT, ZEO_DIR_LEFT, ZEO_DIR_FORWARD, ZEO_DIR_BACKWARD, ZEO_DIR_UP, ZEO_DIR_DOWN, ZEO_DIR_CW, ZEO_DIR_CCW,
};

/*! \brief string for the name of direction.
 *
 * zDirStr() returns a string for the name of a direction identifier \a dir.
 * zDirFromStr() returns a direction identifier for a string \a str.
 * The correspondence between strings and direction identifiers are as follows:
 *  ZEO_DIR_NONE     <-> "none"
 *  ZEO_DIR_RIGHT    <-> "right"
 *  ZEO_DIR_LEFT     <-> "left"
 *  ZEO_DIR_FORWARD  <-> "forward"
 *  ZEO_DIR_BACKWARD <-> "backward"
 *  ZEO_DIR_UP       <-> "up"
 *  ZEO_DIR_DOWN     <-> "down"
 *  ZEO_DIR_CW       <-> "cw"
 *  ZEO_DIR_CCW      <-> "ccw"
 * \return
 * zDirStr() returns a pointer to the string which expresses the name of \a dir.
 * zDirFromStr() returns the corresponding direction identifier.
 */
__ZEO_EXPORT char *zDirStr(zDir dir);
__ZEO_EXPORT zDir zDirFromStr(const char *str);

/*! \brief reverse a direction.
 *
 * zDirRev() returns the reverse direction of \a dir, namely:
 * ZEO_DIR_LEFT for ZEO_DIR_RIGHT, ZEO_DIR_RIGHT for ZEO_DIR_LEFT,
 * ZEO_DIR_BACKWARD for ZEO_DIR_FORWARD, ZEO_DIR_FORWARD for ZEO_DIR_BACKWARD,
 * ZEO_DIR_DOWN for ZEO_DIR_UP and ZEO_DIR_UP for ZEO_DIR_DOWN,
 * and ZEO_DIR_CCW for ZEO_DIR_CW and ZEO_DIR_CW for ZEO_DIR_CCW.
 * When \a dir is ZEO_DIR_NONE, ZEO_DIR_NONE is returned.
 */
__ZEO_EXPORT zDir zDirRev(zDir dir);

__END_DECLS

#ifdef __cplusplus
/* C++ methods common to list classes derived from those defined by ZEDA_DEF_LIST_CLASS. The destructor
 * and destroy() have to be defined for each class. A list can be moved, but not copied. The methods that
 * would make cells shared or lost are not available. */
#define ZEO_LIST_DEF_CLASS_METHOD(list_t,cell_t) \
  list_t() {} \
  list_t(list_t &&src) noexcept { zListMoveTo( &src, this ); } \
  list_t(const list_t &) = delete; \
  list_t &operator=(const list_t &) = delete; \
  ~list_t(); \
  void destroy(); \
  list_t *moveto(list_t *dest) noexcept { \
    if( dest == this ) return dest; \
    dest->destroy(); \
    zListMoveTo( this, dest ); \
    return dest; \
  } \
  list_t *moveto(list_t &dest) noexcept { return moveto( &dest ); } \
  void init() = delete; \
  void insertHead(cell_t *) = delete; \
  void insertTail(cell_t *) = delete; \
  void spliceA(_##list_t *) = delete; \
  void spliceZ(_##list_t *) = delete;

/* C++ methods common to array classes derived from those defined by ZEDA_DEF_ARRAY_CLASS, elements of
 * which own memory. The destructor destroys all the elements. An array can be moved, but not copied.
 * The methods that would make contents of elements shared or lost are not available. */
#define ZEO_ARRAY_DEF_CLASS_METHOD(array_t,cell_t) \
  array_t() {} \
  array_t(int size) : _##array_t( size ) {} \
  array_t(int size, cell_t *_buf) : _##array_t( size, _buf ) {} \
  array_t(array_t &&src) noexcept { src._##array_t::moveto( *this ); } \
  array_t(const array_t &) = delete; \
  array_t &operator=(const array_t &) = delete; \
  ~array_t(){ this->_free(); } \
  array_t *alloc(int size){ this->_free(); return _##array_t::alloc( size ) ? this : NULL; } \
  void assign(int size, cell_t *_buf){ this->_free(); _##array_t::assign( size, _buf ); } \
  void _free(){ \
    if( zArrayIsAllocated( this ) ) \
      for( int i=0; i<zArraySize(this); i++ ) zArrayElemNC(this,i)->destroy(); \
    zArrayFree( this ); \
  } \
  void moveto(array_t *dest){ \
    if( dest == this ) return; \
    dest->_free(); \
    _##array_t::moveto( dest ); \
  } \
  void moveto(array_t &dest){ moveto( &dest ); } \
  array_t *init() = delete; \
  array_t *clone(_##array_t *) const = delete; \
  array_t *clone(_##array_t &) const = delete; \
  cell_t *set(int, const cell_t *) = delete; \
  cell_t *add(cell_t *) = delete; \
  cell_t *insert(int, cell_t *) = delete; \
  bool resize(int) = delete; \
  bool expand(int) = delete; \
  void _delete(int) = delete; \
  bool append(_##array_t *) = delete; \
  bool append(_##array_t &) = delete; \
  void insertsort(cell_t *, int (*)(void*,void*,void*), void *) = delete;

/* C++ aliases */
namespace zeo {
inline char *axisStr(zAxis axis){ return zAxisStr( axis ); }
inline zAxis axisFromStr(const char *str){ return zAxisFromStr( str ); }
inline char *dirStr(zDir dir){ return zDirStr( dir ); }
inline zDir dirFromStr(const char *str){ return zDirFromStr( str ); }
inline zDir dirRev(zDir dir){ return zDirRev( dir ); }
} /* namespace zeo */
#endif /* __cplusplus */

#endif /* __ZEO_MISC_H__ */
