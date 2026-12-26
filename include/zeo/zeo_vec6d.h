/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_vec6d - 6D spatial vector.
 */

#ifndef __ZEO_VEC6D_H__
#define __ZEO_VEC6D_H__

#include <zeo/zeo_vec3d.h>

/*! \struct zVec6D
 * \brief 6D spatial vector for linear/angular quantities.
 */
ZDEF_UNION( __ZEO_CLASS_EXPORT, zVec6D ){
  double e[6];
  zVec3D v[2];
  struct{
    zVec3D lin, ang;
  } t;
#ifdef __cplusplus
  zVec6D();
  zVec6D(double x, double y, double z, double xa, double ya, double za);
  zVec6D(const zVec6D &vec);
  ~zVec6D(){}
  zVec6D &create(double x, double y, double z, double xa, double ya, double za);
  zVec6D &create(const zVec3D &vl, const zVec3D &va);
  zVec6D &copy(zVec6D &dest) const;
  zVec6D &zero();
  bool isEqual(const zVec6D &v) const;
  bool isTol(double tol) const;
  zVec6D operator-() const;
  zVec6D &add(const zVec6D &v);
  zVec6D &sub(const zVec6D &v);
  zVec6D &rev();
  zVec6D &mul(double k);
  zVec6D &div(double k);
  zVec3D &lin();
  const zVec3D &lin() const;
  zVec3D &ang();
  const zVec3D &ang() const;
  zVec6D &setLin(const zVec3D &v);
  zVec6D &setAng(const zVec3D &v);
  zVec6D &operator+=(const zVec6D &v);
  zVec6D &operator-=(const zVec6D &v);
  zVec6D &operator*=(double k);
  zVec6D &operator/=(double k);
  zVec6D &cat(double k, const zVec6D &v);
  double innerProd(const zVec6D &v) const;
  zVec6D &linShift(const zVec3D &pos);
  zVec6D &angShift(const zVec3D &pos);
  /*! \brief 6D zero vector and unit vectors */
  static const zVec6D zvec6Dzero;
  static const zVec6D zvec6Dlinx;
  static const zVec6D zvec6Dliny;
  static const zVec6D zvec6Dlinz;
  static const zVec6D zvec6Dangx;
  static const zVec6D zvec6Dangy;
  static const zVec6D zvec6Dangz;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief 6D zero vector and unit vectors */
#ifdef __cplusplus
#define ZVEC6DZERO ( (zVec6D *)&zVec6D::zvec6Dzero )
#define ZVEC6DLINX ( (zVec6D *)&zVec6D::zvec6Dlinx )
#define ZVEC6DLINY ( (zVec6D *)&zVec6D::zvec6Dliny )
#define ZVEC6DLINZ ( (zVec6D *)&zVec6D::zvec6Dlinz )
#define ZVEC6DANGX ( (zVec6D *)&zVec6D::zvec6Dangx )
#define ZVEC6DANGY ( (zVec6D *)&zVec6D::zvec6Dangy )
#define ZVEC6DANGZ ( (zVec6D *)&zVec6D::zvec6Dangz )
#else
__ZEO_EXPORT const zVec6D zvec6Dzero;
__ZEO_EXPORT const zVec6D zvec6Dlinx;
__ZEO_EXPORT const zVec6D zvec6Dliny;
__ZEO_EXPORT const zVec6D zvec6Dlinz;
__ZEO_EXPORT const zVec6D zvec6Dangx;
__ZEO_EXPORT const zVec6D zvec6Dangy;
__ZEO_EXPORT const zVec6D zvec6Dangz;
#define ZVEC6DZERO ( (zVec6D *)&zvec6Dzero )
#define ZVEC6DLINX ( (zVec6D *)&zvec6Dlinx )
#define ZVEC6DLINY ( (zVec6D *)&zvec6Dliny )
#define ZVEC6DLINZ ( (zVec6D *)&zvec6Dlinz )
#define ZVEC6DANGX ( (zVec6D *)&zvec6Dangx )
#define ZVEC6DANGY ( (zVec6D *)&zvec6Dangy )
#define ZVEC6DANGZ ( (zVec6D *)&zvec6Dangz )
#endif /* __cplusplus */

#define zVec6DLin(u)         ( &(u)->t.lin )
#define zVec6DAng(u)         ( &(u)->t.ang )
#define zVec6DSetLin(u,l)    zVec3DCopy( l, zVec6DLin(u) )
#define zVec6DSetAng(u,r)    zVec3DCopy( r, zVec6DAng(u) )

/*! \brief create a 6D vector.
 *
 * zVec6DCreate() creates a 6D vector \a v from 6 components \a x, \a y,
 * \a z, \a xa, \a ya and \a za.
 * \return
 * zVec6DCreate() returns a pointer \a v.
 */
#define _zVec6DCreate(v,x,y,z,xa,ya,za) do{\
  _zVec3DCreate( zVec6DLin(v), x, y, z );\
  _zVec3DCreate( zVec6DAng(v), xa, ya, za );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DCreate(zVec6D *v, double x, double y, double z, double xa, double ya, double za);

/*! \brief create a 6D vector from two 3D vectors.
 *
 * zVec6DFromVec3D creates a 6D vector \a v from two 3D vectors \a vl
 * and \a va.
 * \return
 * zVec6DFromVec3D returns a pointer \a v.
 */
#define _zVec6DFromVec3D(v,vl,va) do{\
  _zVec3DCopy( vl, zVec6DLin(v) );\
  _zVec3DCopy( va, zVec6DAng(v) );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DFromVec3D(zVec6D *v, const zVec3D *vl, const zVec3D *va);

/*! \brief copy a 6D vector to another.
 *
 * zVec6DCopy() copies a 6D vector \a src to another 6D vector \a dest.
 * \return
 * zVec6DCopy() returns a pointer \a dest.
 */
#define _zVec6DCopy(src,dest) zCopy( zVec6D, src, dest )
__ZEO_EXPORT zVec6D *zVec6DCopy(const zVec6D *src, zVec6D *dest);

/*! \brief zero a 6D vector.
 *
 * zVec6DZero() sets all components of a 6D vector \a v for zeros.
 * \return
 * zVec6DZero() returns a pointer \a v.
 */
#define _zVec6DZero(v) _zVec6DCreate( v, 0, 0, 0, 0, 0, 0 )
#define zVec6DZero(v)  zVec6DCreate( v, 0, 0, 0, 0, 0, 0 )

/*! \brief check if the two 6D vectors are equal.
 *
 * zVec6DMatch() and zVec6DEqual() check if two 6D vectors \a v1 and \a v2
 * are equal. They return a boolean value as a result.
 *
 * zVec6DMatch() strictly compares two vectors \a v1 and \a v2 while
 * zVec6DEqual() checks if the error between \a v1 and \a v2 are
 * sufficiently small.
 * \return
 * zVec6DMatch() and zVec6DEqual() return the true value if \a v1 and \a v2
 * are equal. Otherwise, the false value is returned.
 */
#define _zVec6DMatch(v1,v2) ( _zVec3DMatch( zVec6DLin(v1), zVec6DLin(v2) ) && _zVec3DMatch( zVec6DAng(v1), zVec6DAng(v2) ) )
__ZEO_EXPORT bool zVec6DMatch(const zVec6D *v1, const zVec6D *v2);
#define _zVec6DEqual(v1,v2) ( _zVec3DEqual( zVec6DLin(v1), zVec6DLin(v2) ) && _zVec3DEqual( zVec6DAng(v1), zVec6DAng(v2) ) )
__ZEO_EXPORT bool zVec6DEqual(const zVec6D *v1, const zVec6D *v2);

/*! \brief check if a 6D vector is tiny.
 *
 * zVec6DIsTol() checks if the absolute values of every components of
 * a 6D vector \a v are smaller than \a tol.
 *
 * zVec6DIsTiny() applies zTOL (defined in "zeo_misc.h") to the tolerance
 * of zVec6DIsTol().
 * \return
 * zVec6DIsTol() and zVec6DIsTiny() return the true value when the absolute
 * values of every components of \a v are smaller than \a tol and zTOL,
 * respectively. Otherwise, the false value is returned.
 * \notes
 * \a tol must be positive.
 * \sa
 * zIsTol, zIsTiny
 */
#define _zVec6DIsTol(v,tol) ( _zVec3DIsTol( zVec6DLin(v), tol ) && _zVec3DIsTol( zVec6DAng(v), tol ) )
__ZEO_EXPORT bool zVec6DIsTol(const zVec6D *v, double tol);
#define _zVec6DIsTiny(v) _zVec6DIsTol( v, zTOL )
#define zVec6DIsTiny(v) zVec6DIsTol( v, zTOL )

/* ********************************************************** */
/* arithmetics
 * ********************************************************** */

/*! \brief the four rules of the arithmetics for 6D vector.
 *
 * zVec6DAdd() adds two 6D vectors \a v1 and \a v2 and puts it into \a v.
 *
 * zVec6DSub() subtracts a 6D vector \a v2 from the other \a v1 and puts
 * it into \a v.
 *
 * zVec6DRev() reverses a 6D vector \a v and puts it into \a rv.
 *
 * zVec6DMul() multiplies a 6D vector \a v by a scalar value \a k and
 * puts it into \a mv.
 *
 * zVec6DDiv() divides a 6D vector \a v by a scalar value \a k and puts
 * it into \a dv.
 *
 * zVec6DCat() multiplies a 6D vector \a v2 by a scalar value \a k,
 * concatenates it to the other \a v1 and puts it into \a v.
 *
 * zVec6DAddDRC() directly adds \a v2 to \a v1.
 *
 * zVec6DSubDRC() directly subtracts \a v2 from \a v1.
 *
 * zVec6DRevDRC() directly reverses \a v.
 *
 * zVec6DMulDRC() directly multiplies \a v by \a k.
 *
 * zVec6DDivDRC() directly divides \a v by \a k.
 *
 * zVec6DCat() directly concatenates \a v2 multiplied \a v2 by \a k to \a v1.
 * \return
 * Each function returns a pointer to the result vector.
 *
 * zVec6DDiv() and zVec6DDivDRC() return the null pointer if \a k is zero.
 */
#define _zVec6DAdd(v1,v2,v) do{\
  _zVec3DAdd( zVec6DLin(v1), zVec6DLin(v2), zVec6DLin(v) );\
  _zVec3DAdd( zVec6DAng(v1), zVec6DAng(v2), zVec6DAng(v) );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DAdd(const zVec6D *v1, const zVec6D *v2, zVec6D *v);
#define _zVec6DSub(v1,v2,v) do{\
  _zVec3DSub( zVec6DLin(v1), zVec6DLin(v2), zVec6DLin(v) );\
  _zVec3DSub( zVec6DAng(v1), zVec6DAng(v2), zVec6DAng(v) );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DSub(const zVec6D *v1, const zVec6D *v2, zVec6D *v);
#define _zVec6DRev(v,rv) do{\
  _zVec3DRev( zVec6DLin(v), zVec6DLin(rv) );\
  _zVec3DRev( zVec6DAng(v), zVec6DAng(rv) );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DRev(const zVec6D *v, zVec6D *rv);
#define _zVec6DMul(v,k,mv) do{\
  _zVec3DMul( zVec6DLin(v), k, zVec6DLin(mv) );\
  _zVec3DMul( zVec6DAng(v), k, zVec6DAng(mv) );\
} while(0)
/* division by a scalar value, where the multiplication by the reciprocal is adopted for speed
 * unless the reciprocal is infinity or a subnormal number (see zRawVecDiv() in ZM). It does not
 * check if \a k is zero. */
#define _zVec6DDiv(v,k,dv) do{\
  double __z_vec6d_k = (k), __z_vec6d_ki = 1.0 / __z_vec6d_k;\
  if( _zIsNormalDouble( __z_vec6d_ki ) ){\
    _zVec6DMul( v, __z_vec6d_ki, dv );\
  } else{\
    _zVec3DDiv( zVec6DLin(v), __z_vec6d_k, zVec6DLin(dv) );\
    _zVec3DDiv( zVec6DAng(v), __z_vec6d_k, zVec6DAng(dv) );\
  }\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DMul(const zVec6D *v, double k, zVec6D *mv);
__ZEO_EXPORT zVec6D *zVec6DDiv(const zVec6D *v, double k, zVec6D *dv);
#define _zVec6DCat(v1,k,v2,v) do{\
  _zVec3DCat( zVec6DLin(v1), k, zVec6DLin(v2), zVec6DLin(v) );\
  _zVec3DCat( zVec6DAng(v1), k, zVec6DAng(v2), zVec6DAng(v) );\
} while(0)
__ZEO_EXPORT zVec6D *zVec6DCat(const zVec6D *v1, double k, const zVec6D *v2, zVec6D *v);

#define _zVec6DAddDRC(v1,v2) do{\
  _zVec3DAddDRC( zVec6DLin(v1), zVec6DLin(v2) );\
  _zVec3DAddDRC( zVec6DAng(v1), zVec6DAng(v2) );\
} while(0)
#define zVec6DAddDRC(v1,v2) zVec6DAdd(v1,v2,v1)
#define _zVec6DSubDRC(v1,v2) do{\
  _zVec3DSubDRC( zVec6DLin(v1), zVec6DLin(v2) );\
  _zVec3DSubDRC( zVec6DAng(v1), zVec6DAng(v2) );\
} while(0)
#define zVec6DSubDRC(v1,v2) zVec6DSub(v1,v2,v1)
#define _zVec6DRevDRC(v) do{\
  _zVec3DRevDRC( zVec6DLin(v) );\
  _zVec3DRevDRC( zVec6DAng(v) );\
} while(0)
#define zVec6DRevDRC(v) zVec6DRev(v,v)
#define _zVec6DMulDRC(v,k) do{\
  _zVec3DMulDRC( zVec6DLin(v), k );\
  _zVec3DMulDRC( zVec6DAng(v), k );\
} while(0)
#define _zVec6DDivDRC(v,k) _zVec6DDiv( v, k, v )
#define zVec6DMulDRC(v,k) zVec6DMul(v,k,v)
#define zVec6DDivDRC(v,k) zVec6DDiv(v,k,v)
#define _zVec6DCatDRC(v1,k,v2) do{\
  _zVec3DCatDRC( zVec6DLin(v1), k, zVec6DLin(v2) );\
  _zVec3DCatDRC( zVec6DAng(v1), k, zVec6DAng(v2) );\
} while(0)
#define zVec6DCatDRC(v1,k,v2) zVec6DCat(v1,k,v2,v1)

/*! \brief inner product of two 6D vectors.
 *
 * zVec6DInnerProd() returns the inner product of two 6D vectors
 * \a v1 and \a v2.
 * \retval \a v1 ^T \a v2
 */
#define _zVec6DInnerProd(v1,v2) ( _zVec3DInnerProd( zVec6DLin(v1), zVec6DLin(v2) ) + _zVec3DInnerProd( zVec6DAng(v1), zVec6DAng(v2) ) )
__ZEO_EXPORT double zVec6DInnerProd(const zVec6D *v1, const zVec6D *v2);

/*! \brief shift a 6D vector in 3D space.
 *
 * zVec6DLinShift() shifts the velocity type of a 6D vector \a src at
 * the original point to the equivalent 6D vector \a dest at the point
 * \a pos, namely:
 *  v1 = v0 + w0 x \a pos
 *  w1 = w0
 * where \a src=[v0 w0]^T and \a dest=[v1 w1]^T.
 *
 * zVec6DLinShiftDRC() directly shifts the velocity type of a 6D vector
 * \a vec at the original point to the equivalent 6D vector at the point
 * \a pos.
 *
 * zVec6DAngShift() shifts the force type of a 6D vector \a src which
 * works at \a pos to the equivalent 6D vector \a dest which works at
 * the original point, namely:
 *  f1 = f0
 *  n1 = n0 + \a pos x f0
 * where \a src=[f0 n0]^T and \a dest=[f1 n1]^T.
 *
 * zVec6DAngShiftDRC() directly shifts the force type of a 6D vector \a vec
 * which works at \a pos to the equivalent 6D vector which works at the
 * original point.
 * \return
 * zVec6DLinShift() and zVec6DAngShift() return a pointer \a dest.
 * zVec6DLinShiftDRC() and zVec6DAngShift() return a pointer \a vec.
 */
__ZEO_EXPORT zVec6D *zVec6DLinShift(const zVec6D *src, const zVec3D *pos, zVec6D *dest);
__ZEO_EXPORT zVec6D *zVec6DLinShiftDRC(zVec6D *vec, const zVec3D *pos);
__ZEO_EXPORT zVec6D *zVec6DAngShift(const zVec6D *src, const zVec3D *pos, zVec6D *dest);
__ZEO_EXPORT zVec6D *zVec6DAngShiftDRC(zVec6D *vec, const zVec3D *pos);

/* ********************************************************** */
/* average rate of change
 * ********************************************************** */

/*! \brief average rate of change of a 6D vector.
 *
 * zVec6DAveRate() computes the average rate of change of a 6D vector that
 * changes from \a v1 to \a v2 over an interval \a s, namely, ( \a v2 - \a v1 ) / \a s.
 * The result is put into \a rate.
 * \return
 * zVec6DAveRate() returns a pointer \a rate.
 * If \a s is zero, it returns the null pointer.
 */
__ZEO_EXPORT zVec6D *zVec6DAveRate(const zVec6D *v1, const zVec6D *v2, double s, zVec6D *rate);

/* ********************************************************** */
/* I/O
 * ********************************************************** */

/* read a 6D spatial vector from a ZTK format processor. */
__ZEO_EXPORT zVec6D *zVec6DFromZTK(zVec6D *v, ZTK *ztk);

/*! \brief scan and print a 6D vector.
 *
 * zVec6DFScan() scans six values from the current position of
 * a file \a fp and creates a 6D vector \a v from them.
 * zVec6DScan() scans six values from the standard input.
 *
 * zVec6DFPrint() prints a 6D vector \a v out to the current position
 * of a file \a fp in the following format:
 *  ( x, y, z )
 *  ( xa, ya, za )
 * When the null pointer is given, the following string is printed.
 *  (null 6D vector)
 * zVec6DPrint() prints \a v out to the standard output.
 *
 * zVec6DValueFPrint() prints a 6D vector \a v out to the current
 * position of a file \a fp in the following format without the new line:
 *  x y z xa ya za
 * When the null pointer is given, nothing is printed.
 * zVec6DValuePrint() prints \a v out to the standard output in
 * the same format with zVec6DValueFPrint().
 *
 * zVec6DValueNLFPrint() prints a 6D vector \a v out to the current
 * position of a file \a fp in the same format with zVec6DValueFPrint()
 * and terminates it by the new line.
 * zVec6DValueNLPrint() prints \a v out to the standard output in
 * the same format with zVec6DValueNLFPrint().
 * \return
 * zVec6DFScan() and zVec6DScan() return a pointer \a v.
 *
 * zVec6DFPrint(), zVec6DPrint(), zVec6DValueFPrint(), zVec6DValuePrint(),
 * zVec6DValueNLFPrint() and zVec6DValueNLPrint() return no value.
 */
__ZEO_EXPORT zVec6D *zVec6DFScan(FILE *fp, zVec6D *v);
#define zVec6DScan(v) zVec6DFScan( stdin, (v) )
__ZEO_EXPORT void zVec6DValueFPrint(FILE *fp, const zVec6D *v);
#define zVec6DValuePrint(v) zVec6DValueFPrint( stdout, (v) )
__ZEO_EXPORT void zVec6DValueNLFPrint(FILE *fp, const zVec6D *v);
#define zVec6DValueNLPrint(v) zVec6DValueNLFPrint( stdout, (v) )
__ZEO_EXPORT void zVec6DFPrint(FILE *fp, const zVec6D *v);
#define zVec6DPrint(v) zVec6DFPrint( stdout, (v) )

__END_DECLS

#ifdef __cplusplus
inline zVec6D::zVec6D(){ _zVec6DZero( this ); }
inline zVec6D::zVec6D(double x, double y, double z, double xa, double ya, double za){ _zVec6DCreate( this, x, y, z, xa, ya, za ); }
inline zVec6D::zVec6D(const zVec6D &vec){ _zVec6DCopy( &vec, this ); }
inline zVec6D &zVec6D::create(double x, double y, double z, double xa, double ya, double za){ _zVec6DCreate( this, x, y, z, xa, ya, za ); return *this; }
inline zVec6D &zVec6D::create(const zVec3D &vl, const zVec3D &va){ _zVec6DFromVec3D( this, &vl, &va ); return *this; }
inline zVec6D &zVec6D::copy(zVec6D &dest) const { zVec6DCopy( this, &dest ); return dest; }
inline zVec6D &zVec6D::zero(){ _zVec6DZero( this ); return *this; }
inline bool zVec6D::isEqual(const zVec6D &v) const { return _zVec6DEqual( this, &v ); }
inline bool zVec6D::isTol(double tol=zTOL) const { return _zVec6DIsTol( this, tol ); }
inline zVec6D zVec6D::operator-() const { zVec6D ret; _zVec6DRev( this, &ret ); return ret; }
inline zVec6D &zVec6D::add(const zVec6D &v){ _zVec6DAddDRC( this, &v ); return *this; }
inline zVec6D &zVec6D::sub(const zVec6D &v){ _zVec6DSubDRC( this, &v ); return *this; }
inline zVec6D &zVec6D::rev(){ _zVec6DRevDRC( this ); return *this; }
inline zVec6D &zVec6D::mul(double k){ _zVec6DMulDRC( this, k ); return *this; }
inline zVec6D &zVec6D::div(double k){ zVec6DDivDRC( this, k ); return *this; }
inline zVec3D &zVec6D::lin(){ return *zVec6DLin( this ); }
inline const zVec3D &zVec6D::lin() const { return *zVec6DLin( this ); }
inline zVec3D &zVec6D::ang(){ return *zVec6DAng( this ); }
inline const zVec3D &zVec6D::ang() const { return *zVec6DAng( this ); }
inline zVec6D &zVec6D::setLin(const zVec3D &v){ zVec6DSetLin( this, &v ); return *this; }
inline zVec6D &zVec6D::setAng(const zVec3D &v){ zVec6DSetAng( this, &v ); return *this; }
inline zVec6D &zVec6D::operator+=(const zVec6D &v){ return add( v ); }
inline zVec6D &zVec6D::operator-=(const zVec6D &v){ return sub( v ); }
inline zVec6D &zVec6D::operator*=(double k){ return mul( k ); }
inline zVec6D &zVec6D::operator/=(double k){ return div( k ); }
inline zVec6D &zVec6D::cat(double k, const zVec6D &v){ zVec6DCatDRC( this, k, &v ); return *this; }
inline double zVec6D::innerProd(const zVec6D &v) const { return zVec6DInnerProd( this, &v ); }
inline zVec6D &zVec6D::linShift(const zVec3D &pos){ zVec6DLinShiftDRC( this, &pos ); return *this; }
inline zVec6D &zVec6D::angShift(const zVec3D &pos){ zVec6DAngShiftDRC( this, &pos ); return *this; }

inline zVec6D operator+(const zVec6D &v1, const zVec6D &v2){ zVec6D ret; _zVec6DAdd( &v1, &v2, &ret ); return ret; }
inline zVec6D operator-(const zVec6D &v1, const zVec6D &v2){ zVec6D ret; _zVec6DSub( &v1, &v2, &ret ); return ret; }
inline zVec6D operator*(const zVec6D &v, double k){ zVec6D ret; _zVec6DMul( &v, k, &ret ); return ret; }
inline zVec6D operator*(double k, const zVec6D &v){ zVec6D ret; _zVec6DMul( &v, k, &ret ); return ret; }
inline zVec6D operator/(const zVec6D &v, double k){ zVec6D ret; zVec6DDiv( &v, k, &ret ); return ret; }
inline bool operator==(const zVec6D &v1, const zVec6D &v2){ return _zVec6DMatch( &v1, &v2 ); }
inline std::ostream &operator<<(std::ostream &stream, const zVec6D &vec){
  stream << vec.t.lin << ' ' << vec.t.ang;
  return stream;
}
#endif /* __cplusplus */

#include <zeo/zeo_vec6d_list.h>  /* 6D vector list */

#ifdef __cplusplus
/* C++ aliases */
namespace zeo { namespace vec6D {
inline zVec6D *aveRate(const zVec6D *v1, const zVec6D *v2, double s, zVec6D *rate){ return zVec6DAveRate( v1, v2, s, rate ); }
} } /* namespace zeo::vec6D */
#endif /* __cplusplus */

#endif /* __ZEO_VEC6D_H__ */
