/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_capsule - 3D shapes: capsule.
 */

#ifdef ZEO_SHAPE_DECL_METHOD
zShape3D *createCapsule(const zVec3D *center1, const zVec3D *center2, double radius, int div = 0);
zShape3D *createCapsule(const zVec3D &center1, const zVec3D &center2, double radius, int div = 0);
#else

#ifndef __ZEO_SHAPE3D_CAPSULE_H__
#define __ZEO_SHAPE3D_CAPSULE_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zCapsule3D
 * \brief 3D capsule class.
 */
typedef zCyl3D zCapsule3D;

__BEGIN_DECLS

#define zCapsule3DCenter(cap,i)      zCyl3DCenter( cap, i )
#define zCapsule3DRadius(cap)        zCyl3DRadius( cap )
#define zCapsule3DDiv(cap)           zCyl3DDiv( cap )

#define zCapsule3DSetCenter(cap,i,p) zCyl3DSetCenter( cap, i, p )
#define zCapsule3DSetRadius(cap,r)   zCyl3DSetRadius( cap, r )
#define zCapsule3DSetDiv(cap,d)      zCyl3DSetDiv( cap, d )

/*! \brief initialize, create and copy a 3D capsule.
 *
 * zCapsule3DInit() initializes a 3D capsule \a capsule, setting both
 * centers on the bases for the original point and radius for zero.
 *
 * zCapsule3DCreate() creates a 3D capsule whose two center points on the
 * bases are \a center1 and \a center2, and radius is \a radius.
 * \a div is the number of division for polyhedral approximation.
 * When zero is given for \a div, ZEO_SHAPE_DEFAULT_DIV is set instead.
 *
 * zCapsule3DCopy() copies a 3D capsule \a src to the other \a dest.
 * \return
 * zCapsule3DInit() and zCapsule3DCreate() return a pointer \a capsule.
 * zCapsule3DCopy() returns a pointer \a dest.
 */
#define zCapsule3DCreate(cap,center1,center2,radius,div) zCyl3DCreate( cap, center1, center2, radius, div )
#define zCapsule3DInit(cap)                              zCyl3DInit( cap )
#define zCapsule3DAlloc()                                zCyl3DAlloc()
#define zCapsule3DCopy(src,dest)                         zCyl3DCopy( src, dest )
#define zCapsule3DMirror(src,dest,axis)                  zCyl3DMirror( src, dest, axis )

/*! \brief transform a 3D capsule.
 *
 * zCapsule3DXform() transforms a 3D capsule \a src by a frame \a frame and
 * puts it into \a dest.
 *
 * zCapsule3DXformInv() transforms \a src by the inverse of a frame \a frame
 * and puts it into \a dest.
 * \return
 * zCapsule3DXform() and zCapsule3DXformInv() return a pointer \a dest.
 */
#define zCapsule3DXform(src,frame,dest)    zCyl3DXform( src, frame, dest )
#define zCapsule3DXformInv(src,frame,dest) zCyl3DXformInv( src, frame, dest )

/*! \brief distance from a point to a 3D capsule and inside check.
 *
 * zCapsule3DClosest() calculates the closest point from a 3D point \a point to a 3D capsule \a capsule, and
 * puts it into \a closestpoint. When \a point is inside of \a capsule, it copies \a point to
 * \a closestpoint.
 *
 * zCapsule3DSignedClosest() calculates the closest point from \a point on the boundary of \a capsule, and puts
 * it into \a closestpoint, even if \a point is inside of \a capsule. If there are multiple closest points, one of
 * them is chosen.
 *
 * zCapsule3DDistFromPoint() calculates the distance from \a point to \a capsule.
 *
 * zCapsule3DSignedDistFromPoint() calculates the signed distance from a 3D point \a point to a 3D
 * capsule \a capsule, which is negative if \a point is inside of \a capsule.
 *
 * zCapsule3DPointIsInside() checks if \a point is inside of \a capsule. \a margin is a margin of the
 * inside area outward from the boundary of \a capsule. Namely, \a point is regarded to be inside if the
 * signed distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zCapsule3DClosest() and zCapsule3DDistFromPoint() return the distance from \a point to \a capsule,
 * which is zero if \a point is inside of \a capsule.
 * zCapsule3DSignedClosest() and zCapsule3DSignedDistFromPoint() return the signed distance from \a point
 * to \a capsule.
 *
 * zCapsule3DPointIsInside() returns the true value if \a point is inside of \a capsule, or the false value
 * otherwise.
 */
__ZEO_EXPORT double zCapsule3DClosest(const zCapsule3D *capsule, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zCapsule3DSignedClosest(const zCapsule3D *capsule, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zCapsule3DDistFromPoint(const zCapsule3D *capsule, const zVec3D *point);
__ZEO_EXPORT double zCapsule3DSignedDistFromPoint(const zCapsule3D *capsule, const zVec3D *point);
__ZEO_EXPORT bool zCapsule3DPointIsInside(const zCapsule3D *capsule, const zVec3D *point, double margin);

/*! \brief axis vector and height of a 3D capsule.
 *
 * zCapsule3DAxis() calculates the axis vector of a 3D capsule \a capsule;
 * the axis from the center point on the bottom base to the center point
 * on the top base.
 *
 * zCapsule3DHeight() calculates the height from the bottom base to the top
 * base of a 3D capsule \a capsule.
 * \return
 * zCapsule3DAxis() returns a pointer \a axis.
 * zCapsule3DHeight() returns the calculated height.
 */
#define zCapsule3DAxis(cap,axis) zCyl3DAxis( cap, axis )
__ZEO_EXPORT double zCapsule3DHeight(const zCapsule3D *capsule);

/*! \brief volume of a 3D capsule.
 *
 * zCapsule3DVolume() calculates the volume of a 3D capsule \a capsule.
 * \return
 * zCapsule3DVolume() returns the calculated volume.
 */
__ZEO_EXPORT double zCapsule3DVolume(const zCapsule3D *capsule);

/*! \brief barycenter of a capsule.
 *
 * zCapsule3DBarycenter() calculates the barycenter of a 3D capsule \a capsule.
 * The result is put into \a center.
 * \return
 * zCapsule3DBarycenter() returns a pointer \a center.
 */
#define zCapsule3DBarycenter(cap,center) zCyl3DBarycenter( cap, center )

/*! \brief inertia tensor of a capsule.
 *
 * zCapsule3DBaryInertia() calculates the inertia tensor of a capsuleinder \a capsule about
 * its barycenter, supposing it is a solid. Its density has to be specified
 * by \a density.
 * zCapsule3DBaryInertiaMass() calculates the inertia tensor of \a capsule about its
 * barycenter, where its mass instead of density has to be specified by \a mass.
 * For the both functions, the result is put into \a inertia.
 * \return
 * zCapsule3DBaryInertia() and zCapsule3DBaryInertiaMass() return a pointer \a inertia.
 * \sa
 * zCapsule3DVolume(), zCapsule3DBarycenter()
 */
__ZEO_EXPORT zMat3D *zCapsule3DBaryInertiaMass(const zCapsule3D *capsule, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zCapsule3DBaryInertia(const zCapsule3D *capsule, double density, zMat3D *inertia);

/*! \brief convert a 3D capsule to a polyhedron.
 *
 * zCapsule3DToPH() converts a 3D capsule \a capsule to a polyhedron \a ph as
 * a polygon model. It approximately divides the side face into rectangles
 * by the stored number of division.
 * \a ph should be initialized in advance.
 * \return
 * zCapsule3DToPH() returns a pointer \a ph.
 * \sa
 * zSphere3DToPH, zSphere3DToPH,
 * zCone3DToPH, zCone3DToPHDRC
 */
__ZEO_EXPORT zPH3D *zCapsule3DToPH(const zCapsule3D *capsule, zPH3D *ph);

/*! \brief convert a capsule to a NURBS surface.
 *
 * zCapsule3DToNURBS() converts a capsule \a capsule to a closed NURBS surface \a nurbs, which exactly
 * represents the original shape. \a nurbs is allocated inside.
 * \return
 * zCapsule3DToNURBS() returns a pointer \a nurbs if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zNURBS3D *zCapsule3DToNURBS(const zCapsule3D *capsule, zNURBS3D *nurbs);

/*! \brief print a 3D capsule out to a file in a ZTK format. */
__ZEO_EXPORT void zCapsule3DFPrintZTK(FILE *fp, const zCapsule3D *capsule);

/* methods for abstraction */
__ZEO_EXPORT zShape3DCom zeo_shape3d_capsule_com;

#define zShape3DCapsule(s) ( (zCapsule3D*)(s)->body )

__ZEO_EXPORT zShape3D *zShape3DCapsuleCreate(zShape3D *shape, const zVec3D *center1, const zVec3D *center2, double radius, int div);

__END_DECLS

#ifdef __cplusplus
inline zShape3D *zShape3D::createCapsule(const zVec3D *center1, const zVec3D *center2, double radius, int div){ zShape3D shape; return zShape3DCapsuleCreate( &shape, center1, center2, radius, div ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createCapsule(const zVec3D &center1, const zVec3D &center2, double radius, int div){ zShape3D shape; return zShape3DCapsuleCreate( &shape, &center1, &center2, radius, div ) ? shape.moveto( *this ) : NULL; }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_CAPSULE_H__ */

#endif /* ZEO_SHAPE_DECL_METHOD */
