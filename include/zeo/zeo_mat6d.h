/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_mat6d - 6x6 matrix.
 * This class was originally defined by N. Wakisaka in 2011.
 */

#ifndef __ZEO_MAT6D_H__
#define __ZEO_MAT6D_H__

#include <zeo/zeo_mat3d.h>

/*! \struct zMat6D
 * \brief 6x6 matrix consisting of four 3x3 matrices.
 */
/* The order of matrix components are:
 * |~ m[0]  m[2] ~| = |~ e[0][0]  e[1][0] ~| = |~ ll  al ~|
 * |_ m[1]  m[3] _|   |_ e[0][1]  e[1][1] _|   |_ la  aa _|
 */
ZDEF_UNION( __ZEO_CLASS_EXPORT, zMat6D ){
  zMat3D m[4];    /*!< \brief four 3x3 matrices */
  zMat3D e[2][2]; /*!< \brief 2x2 3x3 matrices */
  struct{
    zMat3D ll, la, al, aa;
  } c;            /*!< \brief 2x2 block matrices */
#ifdef __cplusplus
  zMat6D();
  zMat6D(const zMat3D &m11, const zMat3D &m12, const zMat3D &m21, const zMat3D &m22);
  zMat6D(const zMat6D &mat);
  ~zMat6D(){}
  zMat6D &operator=(const zMat6D &mat);
  zMat6D &create(const zMat3D &m11, const zMat3D &m12, const zMat3D &m21, const zMat3D &m22);
  zMat6D &copy(zMat6D &dest) const;
  zMat6D &zero();
  zMat3D &mat3D(int row, int col);
  const zMat3D &mat3D(int row, int col) const;
  zMat6D &putMat3D(int row, int col, const zMat3D &mat);
  zVec6D row(int i) const;
  zVec6D col(int i) const;
  zMat6D transpose() const;
  zMat6D &operator+=(const zMat6D &mat);
  zMat6D &operator-=(const zMat6D &mat);
  zMat6D &operator*=(double k);
  zMat6D &operator/=(double k);
  zMat6D &add(const zMat6D &mat);
  zMat6D &sub(const zMat6D &mat);
  zMat6D &mul(double k);
  zMat6D &div(double k);
  zMat6D &createDyad(const zVec6D &v1, const zVec6D &v2);
  zVec6D mulT(const zVec6D &v) const;
  zMat6D mulT(const zMat6D &mat) const;
  void fprint(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief create a 6x6 matrix.
 *
 * zMat6DCreate() creates a 6x6 matrix from four 3x3 matrices as follows.
 *  |~ \a m1  \a m2 ~|
 *  |_ \a m3  \a m4 _|
 */
#define _zMat6DCreate(m,m1,m2,m3,m4) do{\
  zMat3DCopy( m1, &(m)->c.ll );\
  zMat3DCopy( m2, &(m)->c.al );\
  zMat3DCopy( m3, &(m)->c.la );\
  zMat3DCopy( m4, &(m)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DCreate(zMat6D *m, const zMat3D *m1, const zMat3D *m2, const zMat3D *m3, const zMat3D *m4);
/*! \brief copy a 6x6 matrix to another */
#define _zMat6DCopy(src,dest) zCopy( zMat6D, src, dest )
__ZEO_EXPORT zMat6D *zMat6DCopy(const zMat6D *src, zMat6D *dest);
/*! \brief put a sub 3x3 matrix into a 6x6 matrix. */
#define zMat6DPutMat3D(m6d,row,col,m3d) zMat3DCopy( m3d, &(m6d)->e[(col)][(row)] )
/*! \brief zero a 6x6 matrix. */
#define _zMat6DZero(m) do{\
  zMat3DZero( &m->c.ll );\
  zMat3DZero( &m->c.la );\
  zMat3DZero( &m->c.al );\
  zMat3DZero( &m->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DZero(zMat6D *m);

/*! \brief transpose of a 6x6 matrix. */
#define _zMat6DT(m,tm) do{\
  _zMat3DT( &(m)->c.ll, &(tm)->c.ll );\
  _zMat3DT( &(m)->c.la, &(tm)->c.al );\
  _zMat3DT( &(m)->c.al, &(tm)->c.la );\
  _zMat3DT( &(m)->c.aa, &(tm)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DT(const zMat6D *m, zMat6D *mout);

/*! \brief abstract row vector from a 6D matrix. */
__ZEO_EXPORT zVec6D *zMat6DRow(const zMat6D *m, int i, zVec6D *v);
/*! \brief abstract column vector from a 6D matrix. */
__ZEO_EXPORT zVec6D *zMat6DCol(const zMat6D *m, int i, zVec6D *v);

/*! \brief add two 6x6 matrices.
 * \a m = \a m1 + \a m2
 */
#define _zMat6DAdd(m1,m2,m) do{\
  _zMat3DAdd( &(m1)->c.ll, &(m2)->c.ll, &(m)->c.ll );\
  _zMat3DAdd( &(m1)->c.la, &(m2)->c.la, &(m)->c.la );\
  _zMat3DAdd( &(m1)->c.al, &(m2)->c.al, &(m)->c.al );\
  _zMat3DAdd( &(m1)->c.aa, &(m2)->c.aa, &(m)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DAdd(const zMat6D *m1, const zMat6D *m2, zMat6D *m);

/*! \brief subtract a 6x6 matrix from another.
 * \a m = \a m1 - \a m2
 */
#define _zMat6DSub(m1,m2,m) do{\
  _zMat3DSub( &(m1)->c.ll, &(m2)->c.ll, &(m)->c.ll );\
  _zMat3DSub( &(m1)->c.la, &(m2)->c.la, &(m)->c.la );\
  _zMat3DSub( &(m1)->c.al, &(m2)->c.al, &(m)->c.al );\
  _zMat3DSub( &(m1)->c.aa, &(m2)->c.aa, &(m)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DSub(const zMat6D *m1, const zMat6D *m2, zMat6D *m);

/*! \brief multiply a 6x6 matrix by a scalar value.
 * \a m = \a k \a m
 */
#define _zMat6DMul(m,k,mm) do{\
  _zMat3DMul( &(m)->c.ll, k, &(mm)->c.ll );\
  _zMat3DMul( &(m)->c.la, k, &(mm)->c.la );\
  _zMat3DMul( &(m)->c.al, k, &(mm)->c.al );\
  _zMat3DMul( &(m)->c.aa, k, &(mm)->c.aa );\
} while(0)
/* division by a scalar value, where the multiplication by the reciprocal is adopted for speed
 * unless the reciprocal is infinity or a subnormal number (see zRawVecDiv() in ZM). It does not
 * check if \a k is zero. */
#define _zMat6DDiv(m,k,dm) do{\
  double __z_mat6d_k = (k), __z_mat6d_ki = 1.0 / __z_mat6d_k;\
  if( _zIsNormalDouble( __z_mat6d_ki ) ){\
    _zMat6DMul( m, __z_mat6d_ki, dm );\
  } else{\
    _zMat3DDiv( &(m)->c.ll, __z_mat6d_k, &(dm)->c.ll );\
    _zMat3DDiv( &(m)->c.la, __z_mat6d_k, &(dm)->c.la );\
    _zMat3DDiv( &(m)->c.al, __z_mat6d_k, &(dm)->c.al );\
    _zMat3DDiv( &(m)->c.aa, __z_mat6d_k, &(dm)->c.aa );\
  }\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DMul(const zMat6D *m, double k, zMat6D *mm);

/*! \brief divide a 6x6 matrix by a scalar value.
 * \a m = 1/\a k \a m
 */
__ZEO_EXPORT zMat6D *zMat6DDiv(const zMat6D *m, double k, zMat6D *dm);

#define _zMat6DAddDRC(m1,m2) do{\
  _zMat3DAddDRC( &(m1)->c.ll, &(m2)->c.ll );\
  _zMat3DAddDRC( &(m1)->c.la, &(m2)->c.la );\
  _zMat3DAddDRC( &(m1)->c.al, &(m2)->c.al );\
  _zMat3DAddDRC( &(m1)->c.aa, &(m2)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DAddDRC(zMat6D *m1, const zMat6D *m2);
#define _zMat6DSubDRC(m1,m2) do{\
  _zMat3DSubDRC( &(m1)->c.ll, &(m2)->c.ll );\
  _zMat3DSubDRC( &(m1)->c.la, &(m2)->c.la );\
  _zMat3DSubDRC( &(m1)->c.al, &(m2)->c.al );\
  _zMat3DSubDRC( &(m1)->c.aa, &(m2)->c.aa );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DSubDRC(zMat6D *m1, const zMat6D *m2);
#define _zMat6DMulDRC(m,k) do{\
  _zMat3DMulDRC( &(m)->c.ll, k );\
  _zMat3DMulDRC( &(m)->c.la, k );\
  _zMat3DMulDRC( &(m)->c.al, k );\
  _zMat3DMulDRC( &(m)->c.aa, k );\
} while(0)
#define _zMat6DDivDRC(m,k) _zMat6DDiv( m, k, m )
__ZEO_EXPORT zMat6D *zMat6DMulDRC(zMat6D *m, double k);
__ZEO_EXPORT zMat6D *zMat6DDivDRC(zMat6D *m, double k);

/*! \brief multiply a 6x1 vector by a 6x6 matrix from the left side.
 * \a vout = \a m \a vin
 */
__ZEO_EXPORT zVec6D *zMulMat6DVec6D(const zMat6D *m, const zVec6D *vin, zVec6D *vout);

/*! \brief multiply a 6x1 vector by the transpose of a 6x6 matrix from the left side.
 * \a vout = \a m^T \a vin
 */
__ZEO_EXPORT zVec6D *zMulMat6DTVec6D(const zMat6D *m, const zVec6D *vin, zVec6D *vout);

/*! \brief multiply a 6x6 matrix by another.
 * \a m = \a m1 \a m2
 */
__ZEO_EXPORT zMat6D *zMulMat6DMat6D(const zMat6D *m1, const zMat6D *m2, zMat6D *m);

/*! \brief multiply a 6x6 matrix by the transpose of another from the left side.
 * \a m = \a m1^T \a m2
 */
__ZEO_EXPORT zMat6D *zMulMat6DTMat6D(const zMat6D *m1, const zMat6D *m2, zMat6D *m);

/*! \brief multiply a 6x6 matrix by the transpose of another from the right side.
 * \a m = \a m1 \a m2^T
 */
__ZEO_EXPORT zMat6D *zMulMat6DMat6DT(const zMat6D *m1, const zMat6D *m2, zMat6D *m);

/*! \brief dyadic product of two 6x1 vectors. */
#define _zMat6DDyad(m,v1,v2) do{\
  _zMat3DDyad( &(m)->c.ll, zVec6DLin(v1), zVec6DLin(v2) );\
  _zMat3DDyad( &(m)->c.la, zVec6DAng(v1), zVec6DLin(v2) );\
  _zMat3DDyad( &(m)->c.al, zVec6DLin(v1), zVec6DAng(v2) );\
  _zMat3DDyad( &(m)->c.aa, zVec6DAng(v1), zVec6DAng(v2) );\
} while(0)
__ZEO_EXPORT zMat6D *zMat6DDyad(zMat6D *m, const zVec6D *v1, const zVec6D *v2);

/*! \brief print a 6x6 matrix out to a file. */
__ZEO_EXPORT void zMat6DFPrint(FILE *fp, const zMat6D *m);
#define zMat6DPrint(m) zMat6DFPrint( stdout, (m) )

__END_DECLS

#ifdef __cplusplus
inline zMat6D::zMat6D(){ zMat6DZero( this ); }
inline zMat6D::zMat6D(const zMat3D &m11, const zMat3D &m12, const zMat3D &m21, const zMat3D &m22){ create( m11, m12, m21, m22 ); }
inline zMat6D::zMat6D(const zMat6D &mat){ zMat6DCopy( &mat, this ); }
inline zMat6D &zMat6D::operator=(const zMat6D &mat){ return &mat == this ? *this : mat.copy( *this ); }
inline zMat6D &zMat6D::create(const zMat3D &m11, const zMat3D &m12, const zMat3D &m21, const zMat3D &m22){ zMat6DCreate( this, &m11, &m12, &m21, &m22 ); return *this; }
inline zMat6D &zMat6D::copy(zMat6D &dest) const { if( &dest != this ) zMat6DCopy( this, &dest ); return dest; }
inline zMat6D &zMat6D::zero(){ zMat6DZero( this ); return *this; }
inline zMat3D &zMat6D::mat3D(int row, int col){ return e[col][row]; }
inline const zMat3D &zMat6D::mat3D(int row, int col) const { return e[col][row]; }
inline zMat6D &zMat6D::putMat3D(int row, int col, const zMat3D &mat){ zMat6DPutMat3D( this, row, col, &mat ); return *this; }
inline zVec6D zMat6D::row(int i) const { zVec6D v; zMat6DRow( this, i, &v ); return v; }
inline zVec6D zMat6D::col(int i) const { zVec6D v; zMat6DCol( this, i, &v ); return v; }
inline zMat6D zMat6D::transpose() const { zMat6D ret; zMat6DT( this, &ret ); return ret; }
inline zMat6D &zMat6D::operator+=(const zMat6D &mat){ return add( mat ); }
inline zMat6D &zMat6D::operator-=(const zMat6D &mat){ return sub( mat ); }
inline zMat6D &zMat6D::operator*=(double k){ return mul( k ); }
inline zMat6D &zMat6D::operator/=(double k){ return div( k ); }
inline zMat6D &zMat6D::add(const zMat6D &mat){ zMat6DAddDRC( this, &mat ); return *this; }
inline zMat6D &zMat6D::sub(const zMat6D &mat){ zMat6DSubDRC( this, &mat ); return *this; }
inline zMat6D &zMat6D::mul(double k){ zMat6DMulDRC( this, k ); return *this; }
inline zMat6D &zMat6D::div(double k){ zMat6DDivDRC( this, k ); return *this; }
inline zMat6D &zMat6D::createDyad(const zVec6D &v1, const zVec6D &v2){ zMat6DDyad( this, &v1, &v2 ); return *this; }
inline zVec6D zMat6D::mulT(const zVec6D &v) const { zVec6D ret; zMulMat6DTVec6D( this, &v, &ret ); return ret; }
inline zMat6D zMat6D::mulT(const zMat6D &mat) const { zMat6D ret; zMulMat6DTMat6D( this, &mat, &ret ); return ret; }
inline void zMat6D::fprint(FILE *fp) const { zMat6DFPrint( fp, this ); }

inline zMat6D operator+(const zMat6D &m1, const zMat6D &m2){ zMat6D ret; zMat6DAdd( &m1, &m2, &ret ); return ret; }
inline zMat6D operator-(const zMat6D &m1, const zMat6D &m2){ zMat6D ret; zMat6DSub( &m1, &m2, &ret ); return ret; }
inline zMat6D operator*(const zMat6D &m, double k){ zMat6D ret; zMat6DMul( &m, k, &ret ); return ret; }
inline zMat6D operator*(double k, const zMat6D &m){ zMat6D ret; zMat6DMul( &m, k, &ret ); return ret; }
inline zVec6D operator*(const zMat6D &m, const zVec6D &v){ zVec6D ret; zMulMat6DVec6D( &m, &v, &ret ); return ret; }
inline zMat6D operator*(const zMat6D &m1, const zMat6D &m2){ zMat6D ret; zMulMat6DMat6D( &m1, &m2, &ret ); return ret; }
inline zMat6D operator/(const zMat6D &m, double k){ zMat6D ret; zMat6DDiv( &m, k, &ret ); return ret; }
#endif /* __cplusplus */

#endif /* __ZEO_MAT6D_H__ */
