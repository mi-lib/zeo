/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_ellips - 3D shapes: ellipsoid.
 */

#ifdef ZEO_SHAPE_DECL_METHOD
zShape3D *createEllips(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rx, double ry, double rz, int div = 0);
zShape3D *createEllips(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double rx, double ry, double rz, int div = 0);
zShape3D *createEllips(const zVec3D *center, double rx, double ry, double rz, int div = 0);
zShape3D *createEllips(const zVec3D &center, double rx, double ry, double rz, int div = 0);
#else

#ifndef __ZEO_SHAPE3D_ELLIPS_H__
#define __ZEO_SHAPE3D_ELLIPS_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zEllips3D
 * \brief 3D ellipsoid class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zEllips3D ){
  zVec3D radius;
  zFrame3D f;
  int div;
};

__BEGIN_DECLS

#define zEllips3DRadius(ellips,d)      ( (ellips)->radius.e[(d)] )
#define zEllips3DRadiusX(ellips)       zEllips3DRadius( ellips, zX )
#define zEllips3DRadiusY(ellips)       zEllips3DRadius( ellips, zY )
#define zEllips3DRadiusZ(ellips)       zEllips3DRadius( ellips, zZ )
#define zEllips3DCenter(ellips)        zFrame3DPos(&(ellips)->f)
#define zEllips3DAxis(ellips,i)        ( &zFrame3DAtt(&(ellips)->f)->v[(i)] )
#define zEllips3DDiv(ellips)           (ellips)->div

#define zEllips3DSetRadius(ellips,d,r) ( zEllips3DRadius(ellips,d) = (r) )
#define zEllips3DSetRadiusX(ellips,r)  zEllips3DSetRadius( ellips, zX, r )
#define zEllips3DSetRadiusY(ellips,r)  zEllips3DSetRadius( ellips, zY, r )
#define zEllips3DSetRadiusZ(ellips,r)  zEllips3DSetRadius( ellips, zZ, r )
#define zEllips3DSetCenter(ellips,c)   zVec3DCopy( c, zEllips3DCenter(ellips) )
#define zEllips3DSetAxis(ellips,i,a)   zVec3DCopy( a, zEllips3DAxis(ellips,i) )
#define zEllips3DSetDiv(ellips,d)      ( zEllips3DDiv(ellips) = (d) )

/*! \brief initialize, create and copy a 3D ellipsoid.
 *
 * zEllips3DInit() initializes a 3D ellipsoid \a ellips,
 * setting its center for the original point and all radi
 * for zero.
 *
 * zEllips3DCreate() creates a 3D ellipsoid whose center
 * is \a c and radius along x, y and z axes are \a rx, \a ry and \a yz,
 * respectively.
 * \a div is the number of division for polyhedral approximation.
 * When zero is given for \a div, ZEO_SHAPE_DEFAULT_DIV is
 * set instead.
 *
 * zEllips3DCopy() copies a 3D ellipsoid \a src to the other \a dest.
 * \return
 * zEllips3DInit() and zEllips3DCreate() return a pointer \a ellips.
 * zEllips3DCopy() returns a pointer \a dest.
 */
__ZEO_EXPORT zEllips3D *zEllips3DCreate(zEllips3D *ellips, const zVec3D *c, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rx, double ry, double rz, int div);
#define zEllips3DCreateAlign(e,c,rx,ry,rz,d) \
  zEllips3DCreate( e, c, ZVEC3DX, ZVEC3DY, ZVEC3DZ, rx, ry, rz, d )
__ZEO_EXPORT zEllips3D *zEllips3DInit(zEllips3D *ellips);
__ZEO_EXPORT ZDEF_ALLOC_FUNCTION_PROTOTYPE( zEllips3D );
__ZEO_EXPORT zEllips3D *zEllips3DCopy(const zEllips3D *src, zEllips3D *dest);
__ZEO_EXPORT zEllips3D *zEllips3DMirror(const zEllips3D *src, zEllips3D *dest, zAxis axis);

/*! \brief transform coordinates of a 3D ellipsoid.
 *
 * zEllips3DXform() transforms a 3D ellipsoid \a src by a frame \a f,
 * and puts it into \a dest.
 *
 * zEllips3DXformInv() transforms \a src by the inverse of a frame
 * \a f and puts it into \a dest.
 * \return
 * zEllips3DXform() and zEllips3DXformInv() return a pointer \a dest.
 */
__ZEO_EXPORT zEllips3D *zEllips3DXform(const zEllips3D *src, const zFrame3D *f, zEllips3D *dest);
__ZEO_EXPORT zEllips3D *zEllips3DXformInv(const zEllips3D *src, const zFrame3D *f, zEllips3D *dest);

/*! \brief distance from a 3D point to a 3D ellipsoid.
 *
 * zEllips3DClosest() calculates the closest point from a 3D
 * point \a p to a 3D ellipsoid \a ellips, and puts it into \a cp.
 * When \a p is inside of \a ellips, it copies \a p to \a cp.
 *
 * zEllips3DSignedClosest() calculates the closest point from \a p on the boundary of \a ellips, and puts
 * it into \a cp, even if \a p is inside of \a ellips. If there are multiple closest points, one of
 * them is chosen.
 *
 * zEllips3DSignedDistFromPoint() calculates the signed distance from a 3D point \a p to a 3D
 * ellipsoid \a ellips, which is negative if \a p is inside of \a ellips.
 *
 * zEllips3DDistFromPoint() calculates the distance from a 3D point
 * \a p to a 3D ellipsoid \a ellips.
 *
 * zEllips3DPointIsInside() checks if a 3D point \a p is inside
 * of a 3D ellipsoid \a ellips. \a margin is a margin of the inside
 * area outward from the boundary of \a ellips. Namely, \a p is regarded to be inside if the signed
 * distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zEllips3DClosest() and zEllips3DDistFromPoint() return the distance from \a p to \a ellips, which
 * is zero if \a p is inside of \a ellips.
 * zEllips3DSignedClosest() and zEllips3DSignedDistFromPoint() return the signed distance from \a p
 * to \a ellips.
 *
 * zEllips3DPointIsInside() returns the true value if \a p is
 * inside of \a ellips, or the false value otherwise.
 */
__ZEO_EXPORT double zEllips3DClosest(const zEllips3D *ellips, const zVec3D *p, zVec3D *cp);
__ZEO_EXPORT double zEllips3DSignedClosest(const zEllips3D *ellips, const zVec3D *p, zVec3D *cp);
__ZEO_EXPORT double zEllips3DSignedDistFromPoint(const zEllips3D *ellips, const zVec3D *p);
__ZEO_EXPORT double zEllips3DDistFromPoint(const zEllips3D *ellips, const zVec3D *p);
__ZEO_EXPORT bool zEllips3DPointIsInside(const zEllips3D *ellips, const zVec3D *p, double margin);

/*! \brief calculate volume a 3D ellipsoid.
 *
 * zEllips3DVolume() calculates the volume of a 3D ellipsoid
 * \a ellips.
 * \return
 * zEllips3DVolume() returns the calculated volume.
 */
__ZEO_EXPORT double zEllips3DVolume(const zEllips3D *ellips);

/*! \brief inertia tensor of a 3D ellipsoid.
 *
 * zEllips3DBaryInertia() calculates the inertia tensor of an ellipsoid \a ellips
 * about its barycenter, supposing it is a solid. Its density has to be
 * specified by \a density.
 * zEllips3DBaryInertiaMass() calculates the inertia tensor of \a ellips about
 * its barycenter, where its mass instead of density has to be specified by
 * \a mass.
 * For the both functions, the result is put into \a inertia.
 * \return
 * zEllips3DBaryInertia() and zEllips3DBaryInertiaMass() return a pointer \a inertia.
 * \sa
 * zEllips3DVolume()
 */
__ZEO_EXPORT zMat3D *zEllips3DBaryInertiaMass(const zEllips3D *ellips, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zEllips3DBaryInertia(const zEllips3D *ellips, double density, zMat3D *inertia);

/*! \brief convert a sphere to an instance of ellipsoid. */
__ZEO_EXPORT zEllips3D *zSphere3DToEllips3D(const zSphere3D *sphere, zEllips3D *ellips);

/*! \brief convert an ellipsoid to a polyhedron.
 *
 * zEllips3DToPH() converts an ellipsoid \a ellips to a
 * polyhedron \a ph as a polygon model. \a ph should be
 * initialized in advance.
 * It approximately divides the face into rectangles
 * by the stored number of division.
 * \return
 * zEllips3DToPH() returns a pointer \a ph.
 * \sa
 * zCyl3DToPH(), zCyl3DToPHDRC(), zCone3DToPH(), zCone3DToPHDRC()
 */
/* default longitudinal & latitudinal division number are the same. */
__ZEO_EXPORT zPH3D *zEllips3DToPH(const zEllips3D *ellips, zPH3D *ph);

/*! \brief convert an ellipsoid to a NURBS surface.
 *
 * zEllips3DToNURBS() converts an ellipsoid \a ellips to a closed NURBS surface \a nurbs, which exactly
 * represents the original shape. \a nurbs is allocated inside.
 * \return
 * zEllips3DToNURBS() returns a pointer \a nurbs if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zNURBS3D *zEllips3DToNURBS(const zEllips3D *ellips, zNURBS3D *nurbs);

/*! \brief print a 3D ellipsoid out to a file in a ZTK format. */
__ZEO_EXPORT void zEllips3DFPrintZTK(FILE *fp, const zEllips3D *ellips);

/* methods for abstraction */
__ZEO_EXPORT zShape3DCom zeo_shape3d_ellips_com;

#define zShape3DEllips(s) ( (zEllips3D*)(s)->body )

__ZEO_EXPORT zShape3D *zShape3DEllipsCreate(zShape3D *shape, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rx, double ry, double rz, int div);
__ZEO_EXPORT zShape3D *zShape3DEllipsCreateAlign(zShape3D *shape, const zVec3D *c, double rx, double ry, double rz, int div);

__END_DECLS

#ifdef __cplusplus
inline zShape3D *zShape3D::createEllips(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rx, double ry, double rz, int div){ zShape3D shape; return zShape3DEllipsCreate( &shape, center, ax, ay, az, rx, ry, rz, div ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createEllips(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double rx, double ry, double rz, int div){ zShape3D shape; return zShape3DEllipsCreate( &shape, &center, &ax, &ay, &az, rx, ry, rz, div ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createEllips(const zVec3D *center, double rx, double ry, double rz, int div){ zShape3D shape; return zShape3DEllipsCreateAlign( &shape, center, rx, ry, rz, div ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createEllips(const zVec3D &center, double rx, double ry, double rz, int div){ zShape3D shape; return zShape3DEllipsCreateAlign( &shape, &center, rx, ry, rz, div ) ? shape.moveto( *this ) : NULL; }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_ELLIPS_H__ */

#endif /* ZEO_SHAPE_DECL_METHOD */
