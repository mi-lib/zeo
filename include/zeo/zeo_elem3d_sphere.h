/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d_sphere - 3D sphere.
 */

#ifndef __ZEO_ELEM3D_SPHERE_H__
#define __ZEO_ELEM3D_SPHERE_H__

/* NOTE: never include this header file in user programs. */

/*! \brief default number of division in conversion from smooth curves to polygonal models. */
#define ZEO_ELEM_DEFAULT_DIV 32

#ifdef __cplusplus
ZDECL_STRUCT( zVec3DData );
#endif /* __cplusplus */

/*! \struct zSphere3D
 * \brief 3D sphere class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zSphere3D ){
  zVec3D center;
  double radius;
  int div;
#ifdef __cplusplus
 public:
  zSphere3D() : center{*ZVEC3DZERO}, radius{0}, div{ZEO_ELEM_DEFAULT_DIV} {}
  zSphere3D *create(const zVec3D *_center, double _radius, int _div = 0);
  zSphere3D *create(const zVec3D &_center, double _radius, int _div = 0);
  zSphere3D *create(double _radius, int _div = 0);
  zSphere3D *init();
  zSphere3D *from2(const zVec3D *point1, const zVec3D *point2);
  zSphere3D *from2(const zVec3D &point1, const zVec3D &point2);
  zSphere3D *from3(const zVec3D *point1, const zVec3D *point2, const zVec3D *point3);
  zSphere3D *from3(const zVec3D &point1, const zVec3D &point2, const zVec3D &point3);
  zSphere3D *from4(const zVec3D *point1, const zVec3D *point2, const zVec3D *point3, const zVec3D *point4);
  zSphere3D *from4(const zVec3D &point1, const zVec3D &point2, const zVec3D &point3, const zVec3D &point4);
  zSphere3D *fit(zVec3DData *data);
  zSphere3D *fit(zVec3DData &data);
  zSphere3D *mirror(zSphere3D *dest, zAxis axis = zY) const;
  zSphere3D *mirror(zSphere3D &dest, zAxis axis = zY) const;
  zSphere3D *xform(const zFrame3D *frame, zSphere3D *dest) const;
  zSphere3D *xform(const zFrame3D &frame, zSphere3D &dest) const;
  zSphere3D *xformInv(const zFrame3D *frame, zSphere3D *dest) const;
  zSphere3D *xformInv(const zFrame3D &frame, zSphere3D &dest) const;
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D *point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D &point, zVec3D *closestpoint) const;
  double signedDistanceFromPoint(const zVec3D *point) const;
  double signedDistanceFromPoint(const zVec3D &point) const;
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec3D &point, double margin = zTOL) const;
  double volume() const;
  zMat3D *baryInertiaMass(double mass, zMat3D *inertia) const;
  zMat3D *baryInertia(double density, zMat3D *inertia) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zSphere3DCenter(s)      ( &(s)->center )
#define zSphere3DRadius(s)      (s)->radius
#define zSphere3DDiv(s)         (s)->div

#define zSphere3DSetCenter(s,c) zVec3DCopy( c, zSphere3DCenter(s) )
#define zSphere3DSetRadius(s,r) ( zSphere3DRadius(s) = (r) )
#define zSphere3DSetDiv(s,d)    ( zSphere3DDiv(s) = (d) )

/*! \brief initialize, create and copy a 3D sphere.
 *
 * zSphere3DInit() initializes a 3D sphere \a sphere by setting its center for the original point and
 * radius for zero.
 *
 * zSphere3DCreate() creates a 3D sphere whose center is at \a center and radius is \a radius.
 * \a div is the number of division for polyhedral approximation.
 * When zero is given for \a div, ZEO_ELEM_DEFAULT_DIV is set instead.
 *
 * zSphere3DCopy() copies a 3D sphere \a src to the other \a dest.
 * \return
 * Each of zSphere3DInit() and zSphere3DCreate() returns a pointer \a sphere.
 * zSphere3DCopy() returns the pointer \a dest.
 */
__ZEO_EXPORT zSphere3D *zSphere3DCreate(zSphere3D *sphere, const zVec3D *center, double radius, int div);
__ZEO_EXPORT zSphere3D *zSphere3DInit(zSphere3D *sphere);
__ZEO_EXPORT ZDEF_ALLOC_FUNCTION_PROTOTYPE( zSphere3D );
__ZEO_EXPORT zSphere3D *zSphere3DCopy(const zSphere3D *src, zSphere3D *dest);
__ZEO_EXPORT zSphere3D *zSphere3DMirror(const zSphere3D *src, zSphere3D *dest, zAxis axis);

/*! \brief transform coordinates of a 3D sphere.
 *
 * zSphere3DXform() transforms coordinates of a 3D sphere \a src by a frame \a frame and puts it into \a dest.
 *
 * zSphere3DXformInv() transforms \a src by the inverse of a frame \a frame and puts it into \a dest.
 * \return
 * zSphere3DXform() and zSphere3DXformInv() return the pointer \a dest.
 */
__ZEO_EXPORT zSphere3D *zSphere3DXform(const zSphere3D *src, const zFrame3D *frame, zSphere3D *dest);
__ZEO_EXPORT zSphere3D *zSphere3DXformInv(const zSphere3D *src, const zFrame3D *frame, zSphere3D *dest);

/*! \brief distance from a 3D point to a 3D sphere.
 *
 * zSphere3DClosest() calculates the closest point from a 3D point \a point to a 3D sphere \a sphere and
 * puts it into \a closestpoint. When \a point is inside of \a sphere, it copies \a point to \a closestpoint.
 *
 * zSphere3DSignedClosest() calculates the closest point from \a point on the boundary of \a sphere, and puts
 * it into \a closestpoint, even if \a point is inside of \a sphere. If there are multiple closest points, one of
 * them is chosen.
 *
 * zSphere3DSignedDistFromPoint() calculates the signed distance from a 3D point \a point to a 3D
 * sphere \a sphere, which is negative if \a point is inside of \a sphere.
 *
 * zSphere3DDistFromPoint() calculates the distance from \a point to \a sphere, which is zero if
 * \a point is inside of \a sphere.
 *
 * zSphere3DPointIsInside() checks if a 3D point \a point is inside of a 3D sphere \a sphere. \a margin is
 * a margin of the inside area outward from the boundary of \a sphere. Namely, \a point is regarded to
 * be inside if the signed distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zSphere3DClosest() and zSphere3DDistFromPoint() return the distance from \a point to \a sphere.
 * zSphere3DSignedClosest() and zSphere3DSignedDistFromPoint() return the signed distance from \a point
 * to \a sphere.
 *
 * zSphere3DPointIsInside() returns the true value if \a point is inside of \a sphere, or the false value
 * otherwise.
 */
__ZEO_EXPORT double zSphere3DClosest(const zSphere3D *sphere, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zSphere3DSignedClosest(const zSphere3D *sphere, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zSphere3DSignedDistFromPoint(const zSphere3D *sphere, const zVec3D *point);
__ZEO_EXPORT double zSphere3DDistFromPoint(const zSphere3D *sphere, const zVec3D *point);
__ZEO_EXPORT bool zSphere3DPointIsInside(const zSphere3D *sphere, const zVec3D *point, double margin);

/*! \brief create a 3D sphere from two points at both ends of diameter. */
__ZEO_EXPORT zSphere3D *zSphere3DFrom2(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2);

/*! \brief create a 3D sphere from three points to include their circumcircle as the great circle.
 * It returns the null pointer if the three points are collinear. */
__ZEO_EXPORT zSphere3D *zSphere3DFrom3(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3);

/*! \brief create a 3D sphere from four points as the circumscribing sphere of them.
 * It returns the null pointer if the four points are coplanar. */
__ZEO_EXPORT zSphere3D *zSphere3DFrom4(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3, const zVec3D *v4);

/*! \brief volume of a 3D sphere.
 *
 * zSphere3DVolume() calculates the volume of a 3D sphere \a sphere.
 * \return
 * zSphere3DVolume() returns the calculated volume.
 */
__ZEO_EXPORT double zSphere3DVolume(const zSphere3D *sphere);

/*! \brief inertia tensor of a 3D sphere.
 *
 * zSphere3DBaryInertia() calculates the inertia tensor of a sphere \a sphere about its barycenter,
 * supposing it is a solid. Its density has to be specified by \a density.
 * zSphere3DBaryInertiaMass() calculates the inertia tensor of \a sphere about its barycenter, where
 * its mass instead of density has to be specified by \a mass.
 * For the both functions, the result is put into \a inertia.
 * \return
 * zSphere3DBaryInertia() and zSphere3DBaryInertiaMass() return a pointer \a inertia.
 * \sa
 * zSphere3DVolume()
 */
__ZEO_EXPORT zMat3D *zSphere3DBaryInertiaMass(const zSphere3D *sphere, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zSphere3DBaryInertia(const zSphere3D *sphere, double density, zMat3D *inertia);

__END_DECLS

#ifdef __cplusplus
inline zSphere3D *zSphere3D::create(const zVec3D *_center, double _radius, int _div){ return zSphere3DCreate( this, _center, _radius, _div ); }
inline zSphere3D *zSphere3D::create(const zVec3D &_center, double _radius, int _div){ return zSphere3DCreate( this, &_center, _radius, _div ); }
inline zSphere3D *zSphere3D::create(double _radius, int _div){ return zSphere3DCreate( this, ZVEC3DZERO, _radius, _div ); }
inline zSphere3D *zSphere3D::init(){ return zSphere3DInit( this ); }
inline zSphere3D *zSphere3D::from2(const zVec3D *point1, const zVec3D *point2){ return zSphere3DFrom2( this, point1, point2 ); }
inline zSphere3D *zSphere3D::from2(const zVec3D &point1, const zVec3D &point2){ return zSphere3DFrom2( this, &point1, &point2 ); }
inline zSphere3D *zSphere3D::from3(const zVec3D *point1, const zVec3D *point2, const zVec3D *point3){ return zSphere3DFrom3( this, point1, point2, point3 ); }
inline zSphere3D *zSphere3D::from3(const zVec3D &point1, const zVec3D &point2, const zVec3D &point3){ return zSphere3DFrom3( this, &point1, &point2, &point3 ); }
inline zSphere3D *zSphere3D::from4(const zVec3D *point1, const zVec3D *point2, const zVec3D *point3, const zVec3D *point4){ return zSphere3DFrom4( this, point1, point2, point3, point4 ); }
inline zSphere3D *zSphere3D::from4(const zVec3D &point1, const zVec3D &point2, const zVec3D &point3, const zVec3D &point4){ return zSphere3DFrom4( this, &point1, &point2, &point3, &point4 ); }
inline zSphere3D *zSphere3D::mirror(zSphere3D *dest, zAxis axis) const { return zSphere3DMirror( this, dest, axis ); }
inline zSphere3D *zSphere3D::mirror(zSphere3D &dest, zAxis axis) const { return zSphere3DMirror( this, &dest, axis ); }
inline zSphere3D *zSphere3D::xform(const zFrame3D *frame, zSphere3D *dest) const { return zSphere3DXform( this, frame, dest ); }
inline zSphere3D *zSphere3D::xform(const zFrame3D &frame, zSphere3D &dest) const { return zSphere3DXform( this, &frame, &dest ); }
inline zSphere3D *zSphere3D::xformInv(const zFrame3D *frame, zSphere3D *dest) const { return zSphere3DXformInv( this, frame, dest ); }
inline zSphere3D *zSphere3D::xformInv(const zFrame3D &frame, zSphere3D &dest) const { return zSphere3DXformInv( this, &frame, &dest ); }
inline double zSphere3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zSphere3DClosest( this, point, closestpoint ); }
inline double zSphere3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zSphere3DClosest( this, &point, closestpoint ); }
inline double zSphere3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zSphere3DSignedClosest( this, point, closestpoint ); }
inline double zSphere3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zSphere3DSignedClosest( this, &point, closestpoint ); }
inline double zSphere3D::signedDistanceFromPoint(const zVec3D *point) const { return zSphere3DSignedDistFromPoint( this, point ); }
inline double zSphere3D::signedDistanceFromPoint(const zVec3D &point) const { return zSphere3DSignedDistFromPoint( this, &point ); }
inline double zSphere3D::distanceFromPoint(const zVec3D *point) const { return zSphere3DDistFromPoint( this, point ); }
inline double zSphere3D::distanceFromPoint(const zVec3D &point) const { return zSphere3DDistFromPoint( this, &point ); }
inline bool zSphere3D::pointIsInside(const zVec3D *point, double margin) const { return zSphere3DPointIsInside( this, point, margin ); }
inline bool zSphere3D::pointIsInside(const zVec3D &point, double margin) const { return zSphere3DPointIsInside( this, &point, margin ); }
inline double zSphere3D::volume() const { return zSphere3DVolume( this ); }
inline zMat3D *zSphere3D::baryInertiaMass(double mass, zMat3D *inertia) const { return zSphere3DBaryInertiaMass( this, mass, inertia ); }
inline zMat3D *zSphere3D::baryInertia(double density, zMat3D *inertia) const { return zSphere3DBaryInertia( this, density, inertia ); }
#endif /* __cplusplus */

/*! \struct zSphere3DList
 * \brief list of 3D spheres.
 *
 * In C++, the destructor frees all cells of the list. A cell taken out by deleteHead(), deleteTail() or
 * purge() has to be freed by the caller.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zSphere3DList, zSphere3DListCell, zSphere3D );
struct zSphere3DList : public _zSphere3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zSphere3DList, zSphere3DListCell )
  zSphere3DListCell *add(const zSphere3D *sphere);
  zSphere3DListCell *add(const zSphere3D &sphere);
};
#else
ZEDA_DEF_LIST_CLASS( zSphere3DList, zSphere3DListCell, zSphere3D );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief add a 3D sphere to a list.
 *
 * zSphere3DListAdd() adds a copy of a 3D sphere \a sphere at the head of a list of 3D spheres \a list.
 * \return
 * zSphere3DListAdd() returns a pointer to the newly added cell. If it fails to allocate memory, the null
 * pointer is returned.
 */
__ZEO_EXPORT zSphere3DListCell *zSphere3DListAdd(zSphere3DList *list, const zSphere3D *sphere);

/*! \brief destroy a list of 3D spheres. */
#define zSphere3DListDestroy(list) zListDestroy( zSphere3DListCell, list )

__END_DECLS

#ifdef __cplusplus
inline zSphere3DList::~zSphere3DList(){ this->destroy(); }
inline void zSphere3DList::destroy(){ zSphere3DListDestroy( this ); }
inline zSphere3DListCell *zSphere3DList::add(const zSphere3D *sphere){ return zSphere3DListAdd( this, sphere ); }
inline zSphere3DListCell *zSphere3DList::add(const zSphere3D &sphere){ return zSphere3DListAdd( this, &sphere ); }
#endif /* __cplusplus */

#endif /* __ZEO_ELEM3D_SPHERE_H__ */
