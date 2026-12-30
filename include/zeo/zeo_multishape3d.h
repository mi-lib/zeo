/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_multishape3d - multiple 3D shapes.
 */

#ifndef __ZEO_MULTISHAPE3D_H__
#define __ZEO_MULTISHAPE3D_H__

#include <zeo/zeo_shape3d.h>

/*! \struct zMultiShape3D
 * \brief multiple 3D shape class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zMultiShape3D ){
  zShape3DArray shape_array;
  zOpticalInfoArray optic_array;
  zTextureArray texture_array;
#ifdef __cplusplus
  zMultiShape3D();
  ~zMultiShape3D();
  int shapeNum() const;
  zShape3D *shape(int i);
  const zShape3D *shape(int i) const;
  int opticNum() const;
  zOpticalInfo *optic(int i);
  const zOpticalInfo *optic(int i) const;
  int textureNum() const;
  zTexture *texture(int i);
  const zTexture *texture(int i) const;
  zMultiShape3D *init();
  void destroy();
  bool allocOpticArray(int num);
  bool allocTextureArray(int num);
  bool allocShapeArray(int num);
  zMultiShape3D *clone() const;
  zOpticalInfo *findOptic(const char *name);
  const zOpticalInfo *findOptic(const char *name) const;
  zTexture *findTexture(const char *name);
  const zTexture *findTexture(const char *name) const;
  zShape3D *findShape(const char *name);
  const zShape3D *findShape(const char *name) const;
  zOpticalInfo *addOptic(const zOpticalInfo *oi);
  zOpticalInfo *addOptic(const zOpticalInfo &oi);
  bool setShapeOptic(const char *shapename, const char *oiname);
  zShape3D *addShape(const zShape3D *shape);
  zShape3D *addShape(const zShape3D &shape);
  zMultiShape3D *merge(const zMultiShape3D *subms);
  zMultiShape3D *merge(const zMultiShape3D &subms);
  zMultiShape3D *addPH3DList(const zPH3DList *list, const char *basename, const zOpticalInfo *oi);
  zMultiShape3D *addPH3DList(const zPH3DList &list, const char *basename, const zOpticalInfo *oi);
  zMultiShape3D *fromPH3DList(const zPH3DList *list, const char *basename, const zOpticalInfo *oi);
  zMultiShape3D *fromPH3DList(const zPH3DList &list, const char *basename, const zOpticalInfo *oi);
  const zVec3D *contigVert(const zVec3D *point, double *distance) const;
  const zVec3D *contigVert(const zVec3D &point, double *distance) const;
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  zVec3D closest(const zVec3D *point) const;
  zVec3D closest(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin) const;
  bool pointIsInside(const zVec3D &point, double margin) const;
  zMultiShape3D *toPH();
  zVec3DData *exportVertData(zVec3DData *data) const;
  zSphere3D *boundingball(zSphere3D *sphere) const;
  zSphere3D boundingball() const;
  zMultiShape3D *fromOctree(const zVec3DOctree *octree, const zOpticalInfo *oi);
  zMultiShape3D *fromZTK(ZTK *ztk);
  void fprintZTK(FILE *fp) const;
  zMultiShape3D *readZTK(const char filename[]);
  bool writeZTK(const char filename[]) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zMultiShape3DShapeArray(s)    ( &(s)->shape_array )
#define zMultiShape3DShapeNum(s)      zArraySize( zMultiShape3DShapeArray(s) )
#define zMultiShape3DShapeBuf(s)      zArrayBuf( zMultiShape3DShapeArray(s) )
#define zMultiShape3DShape(s,i)       zArrayElem( zMultiShape3DShapeArray(s), i )
#define zMultiShape3DSetShapeNum(s,n) ( zArraySize( zMultiShape3DShapeArray(s) ) = (n) )
#define zMultiShape3DSetShapeBuf(s,b) ( zArrayBuf( zMultiShape3DShapeArray(s) ) = (b) )

#define zMultiShape3DOpticArray(s)    ( &(s)->optic_array )
#define zMultiShape3DOpticNum(s)      zArraySize( zMultiShape3DOpticArray(s) )
#define zMultiShape3DOpticBuf(s)      zArrayBuf( zMultiShape3DOpticArray(s) )
#define zMultiShape3DOptic(s,i)       zArrayElem( zMultiShape3DOpticArray(s), i )
#define zMultiShape3DSetOpticNum(s,n) ( zArraySize( zMultiShape3DOpticArray(s) ) = (n) )
#define zMultiShape3DSetOpticBuf(s,b) ( zArrayBuf( zMultiShape3DOpticArray(s) ) = (b) )

#define zMultiShape3DTextureArray(s)    ( &(s)->texture_array )
#define zMultiShape3DTextureNum(s)      zArraySize( zMultiShape3DTextureArray(s) )
#define zMultiShape3DTextureBuf(s)      zArrayBuf( zMultiShape3DTextureArray(s) )
#define zMultiShape3DTexture(s,i)       zArrayElem( zMultiShape3DTextureArray(s) ,i )
#define zMultiShape3DSetTextureNum(s,n) ( zArraySize( zMultiShape3DTextureArray(s) ) = (n) )
#define zMultiShape3DSetTextureBuf(s,b) ( zArrayBuf( zMultiShape3DTextureArray(s) ) = (b) )

/*! \brief initialize and destroy multiple 3D shapes.
 *
 * zMultiShape3DInit() initializes multiple 3D shapes \a ms,
 * setting all arrays for the null pointer and all the
 * sizes of arrays for 0.
 *
 * zMultiShape3DDestroy() destroys the all inner arrays of \a ms.
 * \return
 * zMultiShape3DInit() returns a pointer to \a ms.
 *
 * zMultiShape3DDestroy() returns no value.
 */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DInit(zMultiShape3D *ms);
__ZEO_EXPORT void zMultiShape3DDestroy(zMultiShape3D *ms);

/*! \brief allocate an array of sets of optical information of multiple 3D shapes */
#define zMultiShape3DAllocOpticArray(ms,num)   zArrayAlloc( zMultiShape3DOpticArray(ms), zOpticalInfo, num )
/*! \brief allocate an array of sets of texture of multiple 3D shapes */
#define zMultiShape3DAllocTextureArray(ms,num) zArrayAlloc( zMultiShape3DTextureArray(ms), zTexture, num )
/*! \brief allocate an array of shapes of multiple 3D shapes */
#define zMultiShape3DAllocShapeArray(ms,num)   zArrayAlloc( zMultiShape3DShapeArray(ms), zShape3D, num )

/*! \brief clone multiple 3D shapes.
 *
 * zMultiShape3DClone() creates a clone of multiple 3D shapes \a org.
 * Sets of optical information and textures in \a org are also cloned and referred to by the cloned shapes.
 * Those out of \a org are not cloned but shared by the shapes in \a org and the clone.
 * \return
 * zMultiShape3DClone() returns a pointer to the newly allocated instance of multiple shapes, if it succeeds.
 * Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DClone(const zMultiShape3D *org);

/*! \brief find a set of optical information, a texture, and a shape of multiple 3D shapes by a name.
 *
 * zMultiShape3DFindOptic(), zMultiShape3DFindTexture() and zMultiShape3DFindShape() find a set of optical
 * information, a texture and a shape with a name \a name in multiple 3D shapes \a ms, respectively.
 * \return
 * These functions return a pointer to the found one, or the null pointer if it is not found. If there are
 * more than one with the same name, the first one is returned.
 */
__ZEO_EXPORT zOpticalInfo *zMultiShape3DFindOptic(const zMultiShape3D *ms, const char *name);
__ZEO_EXPORT zTexture *zMultiShape3DFindTexture(const zMultiShape3D *ms, const char *name);
__ZEO_EXPORT zShape3D *zMultiShape3DFindShape(const zMultiShape3D *ms, const char *name);

/*! \brief add a set of optical information to multiple 3D shapes, and associate it with a shape.
 *
 * zMultiShape3DAddOptic() adds a copy of a set of optical information \a oi to multiple 3D shapes \a ms.
 * If \a oi is already in \a ms, or if \a ms has that with the same name and the same parameters, nothing is
 * added. \a oi has to be named.
 * The array of optical information might be reallocated. Shapes in \a ms are updated to refer to the new
 * one, while the other pointers to optical information in \a ms might become invalid.
 *
 * zMultiShape3DSetShapeOptic() associates a shape named \a shapename in \a ms with a set of optical
 * information named \a oiname in \a ms.
 * \return
 * zMultiShape3DAddOptic() returns a pointer to the set of optical information in \a ms. It returns the null
 * pointer without changing \a ms if \a oi is not named, if \a ms has that with the same name but different
 * parameters, or if it fails to allocate memory.
 *
 * zMultiShape3DSetShapeOptic() returns the true value if it succeeds. If either the shape or the set of
 * optical information is not found, it returns the false value.
 */
__ZEO_EXPORT zOpticalInfo *zMultiShape3DAddOptic(zMultiShape3D *ms, const zOpticalInfo *oi);
__ZEO_EXPORT bool zMultiShape3DSetShapeOptic(zMultiShape3D *ms, const char *shapename, const char *oiname);

/*! \brief add a shape and other multiple shapes to multiple 3D shapes.
 *
 * zMultiShape3DAddShape() adds a copy of a shape \a shape to multiple 3D shapes \a ms. The set of optical
 * information and the texture of \a shape are also added to \a ms, if they are not in \a ms.
 *
 * zMultiShape3DMerge() adds copies of all shapes, sets of optical information and textures of multiple 3D
 * shapes \a subms to \a ms. Sets of optical information and textures that are out of \a subms are not copied
 * but shared by the shapes in \a subms and \a ms.
 *
 * In the both functions, a set of optical information is not added but shared, if \a ms already has that with
 * the same name and the same parameters.
 * \return
 * zMultiShape3DAddShape() returns a pointer to the added shape in \a ms.
 * zMultiShape3DMerge() returns a pointer \a ms.
 * They return the null pointer without changing the contents of \a ms, if \a ms has a shape or a texture with
 * the same name, if \a ms has a set of optical information with the same name but different parameters, or if
 * they fail to allocate memory. zMultiShape3DAddShape() also fails if either the shape, the optical
 * information, or the texture to be added is not named.
 * \notes
 * The arrays in \a ms might be reallocated. Pointers to shapes, optical information and textures in \a ms might
 * become invalid, except those from shapes in \a ms. This also applies to zMultiShape3DAddPH3DList().
 */
__ZEO_EXPORT zShape3D *zMultiShape3DAddShape(zMultiShape3D *ms, const zShape3D *shape);
__ZEO_EXPORT zMultiShape3D *zMultiShape3DMerge(zMultiShape3D *ms, const zMultiShape3D *subms);

/*! \brief convert a list of polyhedra to multiple 3D shapes.
 *
 * zMultiShape3DAddPH3DList() adds copies of polyhedra in a list \a list to multiple 3D shapes \a ms.
 * The added shapes are named as \a basename followed by numbers from 0.
 * \a oi is a set of optical information for all the added shapes, which is added to \a ms in the same way with
 * zMultiShape3DAddOptic(). If it is the null pointer, no optical information is associated with them.
 *
 * zMultiShape3DFromPH3DList() initializes \a ms, and then, converts \a list to \a ms in the same way.
 * \return
 * zMultiShape3DAddPH3DList() and zMultiShape3DFromPH3DList() return a pointer \a ms.
 * They return the null pointer if \a ms has a shape with the same name with any of those to be added, if \a oi
 * cannot be added to \a ms, or if they fail to allocate memory. In these cases, zMultiShape3DAddPH3DList() does
 * not change the contents of \a ms, and zMultiShape3DFromPH3DList() makes \a ms empty.
 * \sa
 * zMultiShape3DAddOptic, zMultiShape3DSetShapeOptic, zPH3DConvexDecomp
 */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DAddPH3DList(zMultiShape3D *ms, const zPH3DList *list, const char *basename, const zOpticalInfo *oi);
__ZEO_EXPORT zMultiShape3D *zMultiShape3DFromPH3DList(zMultiShape3D *ms, const zPH3DList *list, const char *basename, const zOpticalInfo *oi);

/*! \brief contiguous vertex, the closest point, and inside check of multiple shapes.
 *
 * zMultiShape3DContigVert() finds the closest vertex of polyhedra in multiple shapes \a ms to a point
 * \a point. Shapes other than polyhedra are ignored. The distance from \a point to the vertex is stored
 * where \a distance points if it is not the null pointer.
 *
 * zMultiShape3DClosest() finds the closest point on multiple shapes \a ms from \a point, and puts it into
 * \a closestpoint.
 *
 * zMultiShape3DPointIsInside() checks if a point \a p is inside of the multiple shapes \a ms.
 * \a margin is a margin of the inside area outward from the boundary of \a ms.
 * \return
 * zMultiShape3DContigVert() returns a pointer to the found vertex. If \a ms has no polyhedra, it returns
 * the null pointer and sets HUGE_VAL for the distance.
 *
 * zMultiShape3DClosest() returns the distance from \a point to \a closestpoint. If \a ms has no shapes, it
 * returns HUGE_VAL.
 *
 * zMultiShape3DPointIsInside() returns the true value if \a p is inside of \a ms. Otherwise,
 * it returns the false value.
 * \sa
 * zShape3DPointIsInside, zPH3DPointIsInside
 */
__ZEO_EXPORT const zVec3D *zMultiShape3DContigVert(const zMultiShape3D *ms, const zVec3D *point, double *distance);
__ZEO_EXPORT double zMultiShape3DClosest(const zMultiShape3D *ms, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT bool zMultiShape3DPointIsInside(const zMultiShape3D *ms, const zVec3D *point, double margin);

/*! \brief convert multiple shapes to polyhedra. */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DToPH(zMultiShape3D *ms);

/*! \brief export a set of vertices of multiple 3D shapes. */
__ZEO_EXPORT zVec3DData *zMultiShape3DVertData(const zMultiShape3D *ms, zVec3DData *data);

/*! \brief generate the bounding ball of multiple 3D shapes. */
__ZEO_EXPORT zSphere3D *zMultiShape3DBoundingBall(const zMultiShape3D *ms, zSphere3D *boundingball);

/*! \brief convert a 3D octree to multiple 3D shapes. */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DFromOctree(zMultiShape3D *ms, const zVec3DOctree *octree, const zOpticalInfo *oi);

/*! \brief read multiple 3D shapes from a ZTK format processor. */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DFromZTK(zMultiShape3D *ms, ZTK *ztk);

/*! \brief print multiple 3D shapes to the current position of a file in ZTK format. */
__ZEO_EXPORT void zMultiShape3DFPrintZTK(FILE *fp, const zMultiShape3D *ms);

/*! \brief scan multiple 3D shapes from a ZTK format file. */
__ZEO_EXPORT zMultiShape3D *zMultiShape3DReadZTK(zMultiShape3D *ms, const char filename[]);

/*! \brief write multiple 3D shapes to a ZTK format file. */
__ZEO_EXPORT bool zMultiShape3DWriteZTK(const zMultiShape3D *ms, const char filename[]);

__END_DECLS

#ifdef __cplusplus
inline zMultiShape3D::zMultiShape3D(){ zMultiShape3DInit( this ); }
inline zMultiShape3D::~zMultiShape3D(){ zMultiShape3DDestroy( this ); }
inline int zMultiShape3D::shapeNum() const { return zMultiShape3DShapeNum( this ); }
inline zShape3D *zMultiShape3D::shape(int i){ return zMultiShape3DShape( this, i ); }
inline const zShape3D *zMultiShape3D::shape(int i) const { return zMultiShape3DShape( this, i ); }
inline int zMultiShape3D::opticNum() const { return zMultiShape3DOpticNum( this ); }
inline zOpticalInfo *zMultiShape3D::optic(int i){ return zMultiShape3DOptic( this, i ); }
inline const zOpticalInfo *zMultiShape3D::optic(int i) const { return zMultiShape3DOptic( this, i ); }
inline int zMultiShape3D::textureNum() const { return zMultiShape3DTextureNum( this ); }
inline zTexture *zMultiShape3D::texture(int i){ return zMultiShape3DTexture( this, i ); }
inline const zTexture *zMultiShape3D::texture(int i) const { return zMultiShape3DTexture( this, i ); }
inline zMultiShape3D *zMultiShape3D::init(){ return zMultiShape3DInit( this ); }
inline void zMultiShape3D::destroy(){ zMultiShape3DDestroy( this ); }
inline bool zMultiShape3D::allocOpticArray(int num){ this->optic_array.alloc( num ); return zMultiShape3DOpticNum(this) == num; }
inline bool zMultiShape3D::allocTextureArray(int num){ this->texture_array.alloc( num ); return zMultiShape3DTextureNum(this) == num; }
inline bool zMultiShape3D::allocShapeArray(int num){ this->shape_array.alloc( num ); return zMultiShape3DShapeNum(this) == num; }
inline zMultiShape3D *zMultiShape3D::toPH(){ return zMultiShape3DToPH( this ); }
inline zMultiShape3D *zMultiShape3D::clone() const { return zMultiShape3DClone( this ); }
inline zOpticalInfo *zMultiShape3D::findOptic(const char *name){ return zMultiShape3DFindOptic( this, name ); }
inline const zOpticalInfo *zMultiShape3D::findOptic(const char *name) const { return zMultiShape3DFindOptic( this, name ); }
inline zTexture *zMultiShape3D::findTexture(const char *name){ return zMultiShape3DFindTexture( this, name ); }
inline const zTexture *zMultiShape3D::findTexture(const char *name) const { return zMultiShape3DFindTexture( this, name ); }
inline zShape3D *zMultiShape3D::findShape(const char *name){ return zMultiShape3DFindShape( this, name ); }
inline const zShape3D *zMultiShape3D::findShape(const char *name) const { return zMultiShape3DFindShape( this, name ); }
inline zOpticalInfo *zMultiShape3D::addOptic(const zOpticalInfo *oi){ return zMultiShape3DAddOptic( this, oi ); }
inline zOpticalInfo *zMultiShape3D::addOptic(const zOpticalInfo &oi){ return zMultiShape3DAddOptic( this, &oi ); }
inline bool zMultiShape3D::setShapeOptic(const char *shapename, const char *oiname){ return zMultiShape3DSetShapeOptic( this, shapename, oiname ); }
inline zShape3D *zMultiShape3D::addShape(const zShape3D *shape){ return zMultiShape3DAddShape( this, shape ); }
inline zShape3D *zMultiShape3D::addShape(const zShape3D &shape){ return zMultiShape3DAddShape( this, &shape ); }
inline zMultiShape3D *zMultiShape3D::merge(const zMultiShape3D *subms){ return zMultiShape3DMerge( this, subms ); }
inline zMultiShape3D *zMultiShape3D::merge(const zMultiShape3D &subms){ return zMultiShape3DMerge( this, &subms ); }
inline zMultiShape3D *zMultiShape3D::addPH3DList(const zPH3DList *list, const char *basename, const zOpticalInfo *oi = NULL){ return zMultiShape3DAddPH3DList( this, list, basename, oi ); }
inline zMultiShape3D *zMultiShape3D::addPH3DList(const zPH3DList &list, const char *basename, const zOpticalInfo *oi = NULL){ return zMultiShape3DAddPH3DList( this, &list, basename, oi ); }
/* The previous contents are replaced only if the conversion succeeds. */
inline zMultiShape3D *zMultiShape3D::fromPH3DList(const zPH3DList *list, const char *basename, const zOpticalInfo *oi = NULL){
  zMultiShape3D ms;
  if( !zMultiShape3DFromPH3DList( &ms, list, basename, oi ) ) return NULL;
  zMultiShape3DDestroy( this );
  ms.shape_array.moveto( shape_array );
  ms.optic_array.moveto( optic_array );
  return this;
}
inline zMultiShape3D *zMultiShape3D::fromPH3DList(const zPH3DList &list, const char *basename, const zOpticalInfo *oi = NULL){ return fromPH3DList( &list, basename, oi ); }
inline const zVec3D *zMultiShape3D::contigVert(const zVec3D *point, double *distance = NULL) const { return zMultiShape3DContigVert( this, point, distance ); }
inline const zVec3D *zMultiShape3D::contigVert(const zVec3D &point, double *distance = NULL) const { return zMultiShape3DContigVert( this, &point, distance ); }
inline double zMultiShape3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zMultiShape3DClosest( this, point, closestpoint ); }
inline double zMultiShape3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zMultiShape3DClosest( this, &point, closestpoint ); }
inline zVec3D zMultiShape3D::closest(const zVec3D *point) const { zVec3D closestpoint; zMultiShape3DClosest( this, point, &closestpoint ); return closestpoint; }
inline zVec3D zMultiShape3D::closest(const zVec3D &point) const { zVec3D closestpoint; zMultiShape3DClosest( this, &point, &closestpoint ); return closestpoint; }
inline bool zMultiShape3D::pointIsInside(const zVec3D *point, double margin = zTOL) const { return zMultiShape3DPointIsInside( this, point, margin ); }
inline bool zMultiShape3D::pointIsInside(const zVec3D &point, double margin = zTOL) const { return zMultiShape3DPointIsInside( this, &point, margin ); }
inline zVec3DData *zMultiShape3D::exportVertData(zVec3DData *data) const { return zMultiShape3DVertData( this, data ); }
inline zSphere3D *zMultiShape3D::boundingball(zSphere3D *sphere) const { return zMultiShape3DBoundingBall( this, sphere ); }
inline zSphere3D zMultiShape3D::boundingball() const { zSphere3D ball; zMultiShape3DBoundingBall( this, &ball ); return ball; }
inline zMultiShape3D *zMultiShape3D::fromOctree(const zVec3DOctree *octree, const zOpticalInfo *oi = NULL){ return zMultiShape3DFromOctree( this, octree, oi ); }
inline zMultiShape3D *zMultiShape3D::fromZTK(ZTK *ztk){ return zMultiShape3DFromZTK( this, ztk ); }
inline void zMultiShape3D::fprintZTK(FILE *fp) const { zMultiShape3DFPrintZTK( fp, this ); }
inline zMultiShape3D *zMultiShape3D::readZTK(const char filename[]){ return zMultiShape3DReadZTK( this, filename ); }
inline bool zMultiShape3D::writeZTK(const char filename[]) const { return zMultiShape3DWriteZTK( this, filename ); }
#endif /* __cplusplus */

#endif /* __ZEO_MULTISHAPE3D_H__ */
