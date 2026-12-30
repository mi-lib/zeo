/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d - 3D shape.
 */

#ifndef __ZEO_SHAPE3D_H__
#define __ZEO_SHAPE3D_H__

#include <zeo/zeo_nurbs3d.h>
#include <zeo/zeo_render_optic.h>
#include <zeo/zeo_render_texture.h>

/*! \struct zShape3DCom
 * \brief common methods of shape class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zShape3DCom ){
  const char *typestr;
  void *(* _init)(void*);
  void *(* _alloc)(void);
  void *(* _clone)(const void*);
  void *(* _mirror)(const void*,zAxis);
  void (* _destroy)(void*);
  void *(* _xform)(const void*,const zFrame3D*,void*);
  void *(* _xforminv)(const void*,const zFrame3D*,void*);
  double (* _closest)(const void*,const zVec3D*,zVec3D*);
  double (* _signedclosest)(const void*,const zVec3D*,zVec3D*);
  double (* _distfrompoint)(const void*,const zVec3D*);
  double (* _signeddistfrompoint)(const void*,const zVec3D*);
  bool (* _pointisinside)(const void*,const zVec3D*,double);
  double (* _volume)(const void*);
  zVec3D *(* _barycenter)(const void*,zVec3D*);
  zMat3D *(* _baryinertia_m)(const void*,double,zMat3D*);
  zMat3D *(* _baryinertia_d)(const void*,double,zMat3D*);
  zPH3D *(* _toPH)(const void*,zPH3D*);
  zNURBS3D *(* _toNURBS)(const void*,zNURBS3D*);
  void *(* _fromZTK)(void*,ZTK*);
  void (* _fprintZTK)(FILE*,const void*);
};

/*! \struct zShape3D
 * \brief 3D unit shape class
 *
 * In C++, the previous contents are destroyed when a shape is created again. Copying is prohibited. Use
 * clone() to duplicate a shape to another. contigVert() returns the null pointer if the shape is not a polyhedron.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zShape3D ){
  Z_NAMED_CLASS;
  void *body;
  zOpticalInfo *optic;
  zTexture *texture;
  zShape3DCom *com; /* methods */
#ifdef __cplusplus
  zShape3D();
  zShape3D(const char *str);
  zShape3D(const zShape3D &) = delete;
  zShape3D(zShape3D &&src) noexcept;
  zShape3D &operator=(const zShape3D &) = delete;
  zShape3D &operator=(zShape3D &&src) noexcept;
  ~zShape3D();
  zShape3D *init();
  void destroy();
  zShape3D *queryAssign(const char *str);
  zShape3D *clone(zShape3D *dest, zOpticalInfo *oi) const;
  zShape3D *clone(zShape3D &dest, zOpticalInfo *oi) const;
  zShape3D *mirror(zShape3D *dest, zAxis axis = zY) const;
  zShape3D *mirror(zShape3D &dest, zAxis axis = zY) const;
  zShape3D *xform(const zFrame3D *frame, zShape3D *dest) const;
  zShape3D *xform(const zFrame3D &frame, zShape3D &dest) const;
  zShape3D *xformInv(const zFrame3D *frame, zShape3D *dest) const;
  zShape3D *xformInv(const zFrame3D &frame, zShape3D &dest) const;
  const zVec3D *contigVert(const zVec3D *point, double *distance = NULL) const;
  const zVec3D *contigVert(const zVec3D &point, double *distance = NULL) const;
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D *point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D &point, zVec3D *closestpoint) const;
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  double signedDistanceFromPoint(const zVec3D *point) const;
  double signedDistanceFromPoint(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec3D &point, double margin = zTOL) const;
  double volume() const;
  zVec3D *barycenter(zVec3D *center) const;
  zVec3D barycenter() const;
  zMat3D *baryInertiaMass(double mass, zMat3D *inertia) const;
  zMat3D baryInertiaMass(double mass) const;
  zMat3D *baryInertia(double density, zMat3D *inertia) const;
  zMat3D baryInertia(double density) const;
  zMat3D *inertiaMass(double mass, zMat3D *inertia) const;
  zMat3D inertiaMass(double mass) const;
  zMat3D *inertia(double density, zMat3D *_inertia) const;
  zMat3D inertia(double density) const;
  zShape3D *toPH();
  int fillSphere(zSphere3DList *list, double fillratio, double tol) const;
  int fillSphere(zSphere3DList &list, double fillratio, double tol) const;
  zShape3D *toNURBS();
  zVec3DOctree *putInOctree(zVec3DOctree *octree) const;
  zShape3D *readSTL(const char *filename);
  zShape3D *readPLY(const char *filename);
  zShape3D *readOBJ(const char *filename);
#ifdef __ZEO_USE_DAE
  zShape3D *readDAE(const char *filename);
#endif /* __ZEO_USE_DAE */
  void fprintZTK(FILE *fp = stdout) const;
  zShape3D *readZTK(const char *filename);
  bool writeZTK(const char *filename) const;
  zShape3D *read(const char *filename);
#define ZEO_SHAPE_DECL_METHOD
#include <zeo/zeo_shape3d_box.h>     /* box */
#include <zeo/zeo_shape3d_sphere.h>  /* sphere */
#include <zeo/zeo_shape3d_ellips.h>  /* ellipsoid */
#include <zeo/zeo_shape3d_cyl.h>     /* cylinder */
#include <zeo/zeo_shape3d_capsule.h> /* capsule */
#include <zeo/zeo_shape3d_ecyl.h>    /* elliptic cylinder */
#include <zeo/zeo_shape3d_cone.h>    /* cone */
#include <zeo/zeo_shape3d_ph.h>      /* polyhedron */
#include <zeo/zeo_shape3d_nurbs.h>   /* NURBS */
#undef ZEO_SHAPE_DECL_METHOD
 private:
  void destroyBody();         /* destroy only the body */
  zShape3D *moveto(zShape3D &) noexcept; /* replace the contents of another shape */
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zShape3DOptic(shape)        (shape)->optic
#define zShape3DSetOptic(shape,o)   ( (shape)->optic = (o) )
#define zShape3DTexture(shape)      (shape)->texture
#define zShape3DSetTexture(shape,t) ( (shape)->texture = (t) )

/*! \brief initialize a 3D shape instance.
 *
 * zShape3DInit() initializes a 3D shape \a shape as a
 * non-shaped instance.
 * \ret a pointer \a shape
 */
__ZEO_EXPORT zShape3D *zShape3DInit(zShape3D *shape);

/*! \brief assign a method of a 3D shape by referring a string. */
__ZEO_EXPORT zShape3D *zShape3DQueryAssign(zShape3D *shape, const char *str);

/*! \brief destroy a 3D shape instance.
 *
 * zShape3DDestroy() destroys \a shape, freeing its
 * inner parameters.
 */
__ZEO_EXPORT void zShape3DDestroy(zShape3D *shape);

__ZEO_EXPORT zShape3D *zShape3DClone(const zShape3D *org, zShape3D *cln, zOpticalInfo *oi);
__ZEO_EXPORT zShape3D *zShape3DMirror(const zShape3D *src, zShape3D *dest, zAxis axis);

/*! \brief transform coordinates of a 3D shape.
 *
 * zShape3DXform() transforms coordinates of a 3D shape \a src
 * by a frame \a f and puts it into \a dest.
 * \a dest has to be of the same type with \a src, and also has to have the same size if they are
 * polyhedra or NURBS surfaces.
 *
 * zShape3DXformInv() transforms \a src by the inverse of a frame
 * \a f and puts it into \a dest.
 * \return
 * zShape3DXform() and zShape3DXformInv() return a pointer to \a dest. If either \a src or \a dest is
 * empty, or if they mismatch, the null pointer is returned.
 */
__ZEO_EXPORT zShape3D *zShape3DXform(const zShape3D *src, const zFrame3D *frame, zShape3D *dest);
__ZEO_EXPORT zShape3D *zShape3DXformInv(const zShape3D *src, const zFrame3D *frame, zShape3D *dest);

/*! \brief contiguous vertex of a 3D shape to a point.
 *
 * zShape3DContigVert() finds the closest vertex of a 3D shape \a shape to a point \a point. It is only
 * available for polyhedra. The distance from \a point to the vertex is stored where \a distance points if
 * it is not the null pointer.
 * \return
 * zShape3DContigVert() returns a pointer to the contiguous vertex of \a shape. If \a shape is empty or is
 * not a polyhedron, it returns the null pointer and sets HUGE_VAL for the distance.
 */
__ZEO_EXPORT const zVec3D *zShape3DContigVert(const zShape3D *shape, const zVec3D *point, double *distance);

/*! \brief distance from a point to a shape and inside check.
 *
 * zShape3DClosest() finds the closest point from a point \a point on a shape \a shape, and puts it
 * into \a closestpoint. If \a point is inside of \a shape, \a point itself is the closest point.
 * zShape3DSignedClosest() finds the closest point from \a point on the boundary of \a shape, and puts it
 * into \a closestpoint, even if \a point is inside of \a shape. If there are multiple closest points, one
 * of them is chosen.
 * zShape3DDistFromPoint() computes the distance from \a point to \a shape.
 * zShape3DSignedDistFromPoint() computes the signed distance from \a point to \a shape, which is
 * negative if \a point is inside of \a shape.
 *
 * zShape3DPointIsInside() checks if a point \a p is inside of a shape \a shape. \a margin is a margin
 * of the inside area outward from the boundary of \a shape. Namely, \a p is regarded to be inside if
 * the signed distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zShape3DClosest() and zShape3DDistFromPoint() return the distance from \a point to \a shape, which
 * is zero if \a point is inside of \a shape.
 * zShape3DSignedClosest() and zShape3DSignedDistFromPoint() return the signed distance from \a point to \a shape.
 * zShape3DPointIsInside() returns the true value if \a p is inside of \a shape, or the false value otherwise.
 * If \a shape is empty, the distance is HUGE_VAL, \a closestpoint is not updated, and no point is inside.
 * \notes
 * Since a NURBS surface is not necessarily closed, zShape3DClosest() and zShape3DSignedClosest() are
 * identical for it. Both of them find the closest point on the surface and return the non-negative distance.
 * The sign of zShape3DSignedDistFromPoint() for a NURBS surface is determined by the normal vector at the closest
 * point (see zNURBS3DSignedDistFromPoint()).
 * \sa
 * zPH3DPointIsInside
 */
__ZEO_EXPORT double zShape3DClosest(const zShape3D *shape, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zShape3DSignedClosest(const zShape3D *shape, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zShape3DDistFromPoint(const zShape3D *shape, const zVec3D *point);
__ZEO_EXPORT double zShape3DSignedDistFromPoint(const zShape3D *shape, const zVec3D *point);
__ZEO_EXPORT bool zShape3DPointIsInside(const zShape3D *shape, const zVec3D *point, double margin);

/*! \brief volume of a 3D shape. */
__ZEO_EXPORT double zShape3DVolume(const zShape3D *shape);
/*! \brief barycenter of a 3D shape. */
__ZEO_EXPORT zVec3D *zShape3DBarycenter(const zShape3D *shape, zVec3D *center);

/*! \brief inertia tensor about barycenter of a 3D shape from mass. */
__ZEO_EXPORT zMat3D *zShape3DBaryInertiaMass(const zShape3D *shape, double mass, zMat3D *inertia);
/*! \brief inertia tensor about barycenter of a 3D shape. */
__ZEO_EXPORT zMat3D *zShape3DBaryInertia(const zShape3D *shape, double density, zMat3D *inertia);
/*! \brief inertia tensor about origin of a 3D shape from mass. */
__ZEO_EXPORT zMat3D *zShape3DInertiaMass(const zShape3D *shape, double mass, zMat3D *inertia);
/*! \brief inertia tensor about origin of a 3D shape. */
__ZEO_EXPORT zMat3D *zShape3DInertia(const zShape3D *shape, double density, zMat3D *inertia);

/*! \brief convert a shape to a polyhedron.
 *
 * zShape3DToPH() directly converts a 3D shape \a shape to a 3D polyhedron regardless of the current type.
 * If the original type of \a shape is polyhedron, nothing happens.
 * Note that this process is destructive, i.e., not invertible.
 * \return
 * zShape3DToPH() returns a pointer \a shape if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zShape3D *zShape3DToPH(zShape3D *shape);

/*! \brief fill a 3D shape with spheres.
 *
 * zShape3DFillSphere() finds spheres that approximately fill a 3D shape \a shape for collision checking.
 * The result is stored as a list of spheres pointed by \a list. \a shape is not changed.
 * See zPH3DFillSphere() for the meanings of \a fillratio and \a tol.
 * If \a shape is a sphere, \a list has only a copy of it. The other shapes are converted to polyhedra
 * internally, so that \a fillratio and \a tol are for the polyhedron converted from \a shape. A polyhedron
 * and a NURBS surface have to be closed. Otherwise, zShape3DFillSphere() warns it, and the result might be
 * inaccurate.
 *
 * zShape3DFillSphereDefault() does the same with zShape3DFillSphere() with ZEO_FILL_SPHERE_RATIO_DEFAULT
 * and ZEO_FILL_SPHERE_TOL_DEFAULT for \a fillratio and \a tol, respectively.
 * \return
 * zShape3DFillSphere() and zShape3DFillSphereDefault() return the number of spheres, which is always the
 * size of \a list. If \a shape is empty or does not have volume, if \a fillratio is invalid, or if they
 * fail to allocate memory, they return zero and make \a list empty.
 * \sa
 * zPH3DFillSphere
 */
__ZEO_EXPORT int zShape3DFillSphere(const zShape3D *shape, double fillratio, double tol, zSphere3DList *list);
#define zShape3DFillSphereDefault(shape,list) \
  zShape3DFillSphere( shape, ZEO_FILL_SPHERE_RATIO_DEFAULT, ZEO_FILL_SPHERE_TOL_DEFAULT, list )

/*! \brief convert a shape to a NURBS surface.
 *
 * zShape3DToNURBS() directly converts a 3D shape \a shape to a NURBS surface. If the original type of
 * \a shape is NURBS, nothing happens. A polyhedron can be converted only if all the faces are connected
 * (see zPH3DToNURBS()).
 * Note that this process is destructive, i.e., not invertible, and that the volume, the barycenter and
 * the inertia tensor are not available for NURBS surfaces. Clone \a shape in advance if they are needed.
 * \return
 * zShape3DToNURBS() returns a pointer \a shape if it succeeds. Otherwise, it returns the null pointer
 * without changing \a shape.
 */
__ZEO_EXPORT zShape3D *zShape3DToNURBS(zShape3D *shape);

/*! \brief put a 3D shape in a 3D octree.
 *
 * zShape3DPutInOctree() puts a 3D shape \a shape in a 3D octree \a octree. Namely, regions of \a octree
 * that are overlapped with \a shape are occupied by nominal points inside of \a shape.
 * \a octree is internally unified, i.e., if all suboctants of an octant are all non-empty, they are
 * unified to the parent octant, for saving memory.
 * \return
 * zShape3DPutInOctree() return a pointer \a octree.
 */
__ZEO_EXPORT zVec3DOctree *zShape3DPutInOctree(const zShape3D *shape, zVec3DOctree *octree);

/*! \brief read a shape from a STL file. */
__ZEO_EXPORT zShape3D *zShape3DReadFileSTL(zShape3D *shape, const char *filename);
/*! \brief read a shape from a PLY file. */
__ZEO_EXPORT zShape3D *zShape3DReadFilePLY(zShape3D *shape, const char *filename);
/*! \brief read a shape from a OBJ file. */
__ZEO_EXPORT zShape3D *zShape3DReadFileOBJ(zShape3D *shape, const char *filename);
#ifdef __ZEO_USE_DAE
/*! \brief read a shape from a DAE file. */
__ZEO_EXPORT zShape3D *zShape3DReadFileDAE(zShape3D *shape, const char *filename);
#endif /* __ZEO_USE_DAE */

__END_DECLS

/*! \struct zShape3DArray
 * \brief array class of 3D shapes.
 *
 * In C++, the destructor destroys all elements of the array.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zShape3DArray, zShape3D );
struct zShape3DArray : public _zShape3DArray {
  ZEO_ARRAY_DEF_CLASS_METHOD( zShape3DArray, zShape3D )
};
#else
ZEDA_DEF_ARRAY_CLASS( zShape3DArray, zShape3D );
#endif /* __cplusplus */

__BEGIN_DECLS

/* ZTK */

#define ZTK_TAG_ZEO_SHAPE           "zeo::shape"

#define ZTK_KEY_ZEO_SHAPE3D_NAME    "name"
#define ZTK_KEY_ZEO_SHAPE3D_TYPE    "type"
#define ZTK_KEY_ZEO_SHAPE3D_OPTIC   "optic"
#define ZTK_KEY_ZEO_SHAPE3D_TEXTURE "texture"
#define ZTK_KEY_ZEO_SHAPE3D_MIRROR  "mirror"
#define ZTK_KEY_ZEO_SHAPE3D_IMPORT  "import"
#define ZTK_KEY_ZEO_SHAPE3D_POS     "pos"
#define ZTK_KEY_ZEO_SHAPE3D_ATT     "att"
#define ZTK_KEY_ZEO_SHAPE3D_ROT     "rot"
#define ZTK_KEY_ZEO_SHAPE3D_FRAME   "frame"

#define ZTK_KEY_ZEO_SHAPE3D_CENTER  "center"
#define ZTK_KEY_ZEO_SHAPE3D_VERT    "vert"
#define ZTK_KEY_ZEO_SHAPE3D_AX      "ax"
#define ZTK_KEY_ZEO_SHAPE3D_AY      "ay"
#define ZTK_KEY_ZEO_SHAPE3D_AZ      "az"
#define ZTK_KEY_ZEO_SHAPE3D_REF     "ref"
#define ZTK_KEY_ZEO_SHAPE3D_DEPTH   "depth"
#define ZTK_KEY_ZEO_SHAPE3D_WIDTH   "width"
#define ZTK_KEY_ZEO_SHAPE3D_HEIGHT  "height"
#define ZTK_KEY_ZEO_SHAPE3D_RADIUS  "radius"
#define ZTK_KEY_ZEO_SHAPE3D_RX      "rx"
#define ZTK_KEY_ZEO_SHAPE3D_RY      "ry"
#define ZTK_KEY_ZEO_SHAPE3D_RZ      "rz"
#define ZTK_KEY_ZEO_SHAPE3D_DIV     "div"

/*! \brief default number of division in conversion from smooth curves to polygonal models. */
#define ZEO_SHAPE_DEFAULT_DIV ZEO_ELEM_DEFAULT_DIV

/*! \brief scan the number of division for smooth primitives from a ZTK format processor. */
__ZEO_EXPORT int zShape3DDivFromZTK(ZTK *ztk);

/*! \brief scan a 3D shape from a ZTK format processor.
 *
 * zShape3DFromZTK() makes up a 3D shape \a shape from a ZTK \a ztk
 * parsed by a ZTK format processor. An acceptable ZTK format is as
 * follows.
 *
 *  name: <name of a shape>
 *  optic: <name of optical info>
 *  texture: <name of a texture>
 *  type: <type of a shape>
 *
 * followed by key fields that describe actual shapes. The bracketed
 * parts must be replaced by strings. <name> is an arbitrary name to
 * identify the shape. It mustn't include white spaces or tab charactors.
 * <type of a shape> has to be chosen from 'box', 'sphere', 'cylinder',
 * 'cone', 'ellips', 'ellipticcylinder', 'polyhedron' and 'nurbs'.
 *
 * An exceptional description can be done by
 *  mirror: <name of a shape> <name of axis>
 * by which another shape <name of a shape> is mirrored along with an
 * axis <name of axis>.
 *
 * \a sarray, \a oarray and \a tarray are arrays of 3D shapes, optical
 * information sets, and textures, respectively, to be referred.
 * \return
 * zShape3DFromZTK() returns a pointer \a shape.
 */
__ZEO_EXPORT zShape3D *zShape3DFromZTK(zShape3D *shape, zShape3DArray *sarray, zOpticalInfoArray *oarray, zTextureArray *tarray, ZTK *ztk);

/*! \brief print a 3D shape to a file stream.
 *
 * zShape3DFPrintZTK() prints information of \a shape out to
 * the current position of a file \a fp in ZTK format.
 * \return
 * zShape3DFPrintZTK() returns no value.
 */
__ZEO_EXPORT void zShape3DFPrintZTK(FILE *fp, const zShape3D *shape);

/*! \brief read a 3D shape from a ZTK format file. */
__ZEO_EXPORT zShape3D *zShape3DReadZTK(zShape3D *shape, const char filename[]);

/*! \brief write a 3D shape to a ZTK format file. */
__ZEO_EXPORT bool zShape3DWriteZTK(const zShape3D *shape, const char filename[]);

/*! \brief read a 3D shape from a file. */
__ZEO_EXPORT zShape3D *zShape3DReadFile(zShape3D *shape, const char filename[]);

__END_DECLS

#include <zeo/zeo_shape3d_box.h>     /* box */
#include <zeo/zeo_shape3d_sphere.h>  /* sphere */
#include <zeo/zeo_shape3d_ellips.h>  /* ellipsoid */
#include <zeo/zeo_shape3d_cyl.h>     /* cylinder */
#include <zeo/zeo_shape3d_capsule.h> /* capsule */
#include <zeo/zeo_shape3d_ecyl.h>    /* elliptic cylinder */
#include <zeo/zeo_shape3d_cone.h>    /* cone */
#include <zeo/zeo_shape3d_ph.h>      /* polyhedron (for class abstraction) */
#include <zeo/zeo_shape3d_nurbs.h>   /* NURBS (for class abstraction) */

#ifdef __cplusplus
inline zShape3D::zShape3D(){ zShape3DInit( this ); }
inline zShape3D::zShape3D(const char *str) : zShape3D(){ zShape3DQueryAssign( this, str ); }
inline zShape3D::zShape3D(zShape3D &&src) noexcept : zShape3D(){ src.moveto( *this ); }
inline zShape3D &zShape3D::operator=(zShape3D &&src) noexcept { return *src.moveto( *this ); }
inline zShape3D::~zShape3D(){ zShape3DDestroy( this ); }
inline void zShape3D::destroyBody(){
  if( com && body ) com->_destroy( body );
  zFree( body );
  com = NULL;
}
inline zShape3D *zShape3D::moveto(zShape3D &dest) noexcept {
  if( &dest == this ) return &dest;
  zShape3DDestroy( &dest );
  zNameSetPtr( &dest, zNamePtr(this) );
  dest.body = body;
  dest.optic = optic;
  dest.texture = texture;
  dest.com = com;
  zShape3DInit( this );
  return &dest;
}
inline zShape3D *zShape3D::init(){ return zShape3DInit( this ); }
inline void zShape3D::destroy(){ zShape3DDestroy( this ); }
inline zShape3D *zShape3D::queryAssign(const char *str){ destroyBody(); return zShape3DQueryAssign( this, str ); }
inline zShape3D *zShape3D::clone(zShape3D *dest, zOpticalInfo *oi) const { zShape3D shape; return zShape3DClone( this, &shape, oi ) ? shape.moveto( *dest ) : NULL; }
inline zShape3D *zShape3D::clone(zShape3D &dest, zOpticalInfo *oi) const { return clone( &dest, oi ); }
inline zShape3D *zShape3D::mirror(zShape3D *dest, zAxis axis) const {
  zShape3D shape;
  if( !zShape3DMirror( this, &shape, axis ) ) return NULL;
  zNameSetPtr( &shape, zNamePtr(dest) ); /* the name of the destination is kept */
  zNameSetPtr( dest, NULL );
  return shape.moveto( *dest );
}
inline zShape3D *zShape3D::mirror(zShape3D &dest, zAxis axis) const { return mirror( &dest, axis ); }
inline zShape3D *zShape3D::xform(const zFrame3D *frame, zShape3D *dest) const { return zShape3DXform( this, frame, dest ); }
inline zShape3D *zShape3D::xform(const zFrame3D &frame, zShape3D &dest) const { return zShape3DXform( this, &frame, &dest ); }
inline zShape3D *zShape3D::xformInv(const zFrame3D *frame, zShape3D *dest) const { return zShape3DXformInv( this, frame, dest ); }
inline zShape3D *zShape3D::xformInv(const zFrame3D &frame, zShape3D &dest) const { return zShape3DXformInv( this, &frame, &dest ); }
inline const zVec3D *zShape3D::contigVert(const zVec3D *point, double *distance) const { return zShape3DContigVert( this, point, distance ); }
inline const zVec3D *zShape3D::contigVert(const zVec3D &point, double *distance) const { return zShape3DContigVert( this, &point, distance ); }
inline double zShape3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zShape3DClosest( this, point, closestpoint ); }
inline double zShape3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zShape3DClosest( this, &point, closestpoint ); }
inline double zShape3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zShape3DSignedClosest( this, point, closestpoint ); }
inline double zShape3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zShape3DSignedClosest( this, &point, closestpoint ); }
inline double zShape3D::distanceFromPoint(const zVec3D *point) const { return zShape3DDistFromPoint( this, point ); }
inline double zShape3D::distanceFromPoint(const zVec3D &point) const { return zShape3DDistFromPoint( this, &point ); }
inline double zShape3D::signedDistanceFromPoint(const zVec3D *point) const { return zShape3DSignedDistFromPoint( this, point ); }
inline double zShape3D::signedDistanceFromPoint(const zVec3D &point) const { return zShape3DSignedDistFromPoint( this, &point ); }
inline bool zShape3D::pointIsInside(const zVec3D *point, double margin) const { return zShape3DPointIsInside( this, point, margin ); }
inline bool zShape3D::pointIsInside(const zVec3D &point, double margin) const { return zShape3DPointIsInside( this, &point, margin ); }
inline double zShape3D::volume() const { return zShape3DVolume( this ); }
inline zVec3D *zShape3D::barycenter(zVec3D *center) const { return zShape3DBarycenter( this, center ); }
inline zVec3D zShape3D::barycenter() const { zVec3D center; zShape3DBarycenter( this, &center ); return center; }
inline zMat3D *zShape3D::baryInertiaMass(double mass, zMat3D *inertia) const { return zShape3DBaryInertiaMass( this, mass, inertia ); }
inline zMat3D zShape3D::baryInertiaMass(double mass) const { zMat3D inertia; zShape3DBaryInertiaMass( this, mass, &inertia ); return inertia; }
inline zMat3D *zShape3D::baryInertia(double density, zMat3D *inertia) const { return zShape3DBaryInertia( this, density, inertia ); }
inline zMat3D zShape3D::baryInertia(double density) const { zMat3D inertia; zShape3DBaryInertia( this, density, &inertia ); return inertia; }
inline zMat3D *zShape3D::inertiaMass(double mass, zMat3D *inertia) const { return zShape3DInertiaMass( this, mass, inertia ); }
inline zMat3D zShape3D::inertiaMass(double mass) const { zMat3D inertia; zShape3DInertiaMass( this, mass, &inertia ); return inertia; }
inline zMat3D *zShape3D::inertia(double density, zMat3D *_inertia) const { return zShape3DInertia( this, density, _inertia ); }
inline zMat3D zShape3D::inertia(double density) const { zMat3D _inertia; zShape3DInertia( this, density, &_inertia ); return _inertia; }
inline zShape3D *zShape3D::toPH(){ return zShape3DToPH( this ); }
inline int zShape3D::fillSphere(zSphere3DList *list, double fillratio = ZEO_FILL_SPHERE_RATIO_DEFAULT, double tol = ZEO_FILL_SPHERE_TOL_DEFAULT) const { list->destroy(); return zShape3DFillSphere( this, fillratio, tol, list ); }
inline int zShape3D::fillSphere(zSphere3DList &list, double fillratio = ZEO_FILL_SPHERE_RATIO_DEFAULT, double tol = ZEO_FILL_SPHERE_TOL_DEFAULT) const { return fillSphere( &list, fillratio, tol ); }
inline zShape3D *zShape3D::toNURBS(){ return zShape3DToNURBS( this ); }
inline zVec3DOctree *zShape3D::putInOctree(zVec3DOctree *octree) const { return zShape3DPutInOctree( this, octree ); }
inline zShape3D *zShape3D::readSTL(const char *filename){ destroyBody(); return zShape3DReadFileSTL( this, filename ); }
inline zShape3D *zShape3D::readPLY(const char *filename){ destroyBody(); return zShape3DReadFilePLY( this, filename ); }
inline zShape3D *zShape3D::readOBJ(const char *filename){ destroyBody(); return zShape3DReadFileOBJ( this, filename ); }
#ifdef __ZEO_USE_DAE
inline zShape3D *zShape3D::readDAE(const char *filename){ destroyBody(); return zShape3DReadFileDAE( this, filename ); }
#endif /* __ZEO_USE_DAE */
inline void zShape3D::fprintZTK(FILE *fp) const { zShape3DFPrintZTK( fp, this ); }
inline zShape3D *zShape3D::readZTK(const char *filename){ zShape3D shape; return zShape3DReadZTK( &shape, filename ) ? shape.moveto( *this ) : NULL; }
inline bool zShape3D::writeZTK(const char *filename) const { return zShape3DWriteZTK( this, filename ); }
inline zShape3D *zShape3D::read(const char *filename){ zShape3D shape; return zShape3DReadFile( &shape, filename ) ? shape.moveto( *this ) : NULL; }
#endif /* __cplusplus */

__BEGIN_DECLS

/* add the handle to the following list when you create a new shape class. */
#define ZEO_SHAPE_COM_ARRAY \
  zShape3DCom *_zeo_shape_com[] = { \
    &zeo_shape3d_ph_com, \
    &zeo_shape3d_box_com, \
    &zeo_shape3d_sphere_com, &zeo_shape3d_ellips_com, \
    &zeo_shape3d_cyl_com, &zeo_shape3d_capsule_com, &zeo_shape3d_ecyl_com, &zeo_shape3d_cone_com, \
    &zeo_shape3d_nurbs_com, \
    NULL, \
  }

__END_DECLS

#include <zeo/zeo_shape3d_list.h>

#endif /* __ZEO_SHAPE3D_H__ */
