/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d - 3D shape elements.
 */

#ifndef __ZEO_ELEM3D_H__
#define __ZEO_ELEM3D_H__

#include <zeo/zeo_frame3d.h>
#include <zeo/zeo_elemxd.h>

/*! \struct zLine3D
 * \brief 3D line class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a line refers to
 * the given passing point by a pointer. Keep the point while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zLine3D ){
  ZEO_ELEM_LINEXD_DEF_PROPERTY( 3D )
#ifdef __cplusplus
  ZEO_ELEM_LINEXD_DEF_CLASS_METHOD( 3D )
  void commonPerpEnd(const zLine3D *line, zVec3D *p1, zVec3D *p2) const;
  void commonPerpEnd(const zLine3D &line, zVec3D *p1, zVec3D *p2) const;
  zLine3D *commonPerp(const zLine3D *line, zVec3D *org, zLine3D *commonperp) const;
  zLine3D *commonPerp(const zLine3D &line, zVec3D *org, zLine3D *commonperp) const;
  double distanceFromLine(const zLine3D *line) const;
  double distanceFromLine(const zLine3D &line) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zLine3DOrg(line)       zLineXDOrg( 3D, line )
#define zLine3DDir(line)       zLineXDDir( 3D, line )
#define zLine3DSetOrg(line,p)  zLineXDSetOrg( 3D, line, p )
#define zLine3DSetDir(line,d)  zLineXDSetDir( 3D, line, d )

/*! \brief initialize a 3D line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_INIT_PROTOTYPE( 3D );
/*! \brief create a 3D line from a point and a direction vector. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_CREATE_PROTOTYPE( 3D );
/*! \brief create a 3D line from two passing points. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_CREATE_TWOPOINT_PROTOTYPE( 3D );
/*! \brief a 3D point on a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_POINT_PROTOTYPE( 3D );
/*! \brief projection of a 3D point onto a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_PROJ_POINT_PROTOTYPE( 3D );
/*! \brief distance from a 3D point to a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_DIST_FROM_POINT_PROTOTYPE( 3D );
/*! \brief check if a 3D point is on a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_POINT_IS_ON_PROTOTYPE( 3D );

/*! \brief find two end points of the common perpendicular of two 3D lines. */
__ZEO_EXPORT void zLine3DCommonPerpEnd(const zLine3D *line1, const zLine3D *line2, zVec3D *p1, zVec3D *p2);

/*! \brief create the common perpendicular of two 3D lines. */
__ZEO_EXPORT zLine3D *zLine3DCommonPerp(const zLine3D *line1, const zLine3D *line2, zVec3D *origin, zLine3D *commonperp);

/*! \brief distance between two 3D lines. */
__ZEO_EXPORT double zDistLine3DLine3D(const zLine3D *line1, const zLine3D *line2);

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_LINEXD_DEF_METHOD( 3D )
inline void zLine3D::commonPerpEnd(const zLine3D *line, zVec3D *p1, zVec3D *p2) const { zLine3DCommonPerpEnd( this, line, p1, p2 ); }
inline void zLine3D::commonPerpEnd(const zLine3D &line, zVec3D *p1, zVec3D *p2) const { zLine3DCommonPerpEnd( this, &line, p1, p2 ); }
inline zLine3D *zLine3D::commonPerp(const zLine3D *line, zVec3D *org, zLine3D *commonperp) const { return zLine3DCommonPerp( this, line, org, commonperp ); }
inline zLine3D *zLine3D::commonPerp(const zLine3D &line, zVec3D *org, zLine3D *commonperp) const { return zLine3DCommonPerp( this, &line, org, commonperp ); }
inline double zLine3D::distanceFromLine(const zLine3D *line) const { return zDistLine3DLine3D( this, line ); }
inline double zLine3D::distanceFromLine(const zLine3D &line) const { return zDistLine3DLine3D( this, &line ); }
#endif /* __cplusplus */

/*! \struct zEdge3D
 * \brief 3D edge class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that an edge refers to
 * the given vertices by pointers. Keep the vertices while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zEdge3D ){
  ZEO_ELEM_EDGEXD_DEF_PROPERTY( 3D )
#ifdef __cplusplus
  ZEO_ELEM_EDGEXD_DEF_CLASS_METHOD( 3D )
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zEdge3DVert(edge,i)        zEdgeXDVert( 3D, edge, i )
#define zEdge3DVec(edge)           zEdgeXDVec( 3D, edge )

#define zEdge3DSetVert(edge,i,ptr) zEdgeXDSetVert( 3D, edge, i, ptr )
#define zEdge3DSetVec(edge,v)      zEdgeXDSetVec( 3D, edge, v )

/*! \brief initialize and create of a 3D edge.
 *
 * zEdge3DInit() initializes an edge \a e, setting both endpoints for
 * the null vectors.
 *
 * zEdge3DCreate() creates a edge from two endpoints \a v1 and \a v2.
 * \return
 * Each of zEdge3DInit() and zEdge3DCreate() returns a pointer \a e.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_INIT_PROTOTYPE( 3D );
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CREATE_PROTOTYPE( 3D );

/*! \brief path vector of a 3D edge.
 *
 * zEdge3DCalcVec() calculates the path vector from the first endpoint
 * to the second of an edge \a e. The vector is contained by the edge
 * itself within. One can access the path vector by calling zEdge3DVec().
 * \return
 * zEdge3DCalcVec() returns the pointer to the path vector.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CALC_VEC_PROTOTYPE( 3D );

/*! \brief length of a 3D edge. */
#define zEdge3DLen(edge) ZEO_ELEM_EDGEXD_LEN( 3D, edge )
/*! \brief unit direction vector of a 3D edge. */
#define zEdge3DDir(edge,dir) ZEO_ELEM_EDGEXD_DIR( 3D, edge, dir )

/*! \brief distance between a point and a 3D edge.
 *
 * zEdge3DDistFromPoint() calculates the distance from a point \a point to an edge \a edge, namely,
 * the distance from \a point to the closest point on \a edge. When the perpendicular from \a point
 * to \a edge is not on \a edge, it is the distance to the contiguous endpoint of \a edge.
 * \return
 * zEdge3DDistFromPoint() returns the distance between \a point and \a edge.
 * \sa
 * zEdge3DClosest
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_DIST_FROM_POINT_PROTOTYPE( 3D );

/*! \brief check if a point is on a 3D edge. */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_POINT_IS_ON_PROTOTYPE( 3D );

/*! \brief closest point from a 3D point to a 3D edge.
 *
 * zEdge3DClosestFromOrigin() finds the closest point from the origin to a 3D edge composed of two
 * 3D points \a vert0 and \a vert1. The result is put into \a closestpoint.
 * When the perpendicular from the origin to the edge is not in the edge span, it returns the closest
 * point of \a vert0 and \a vert1 to the origin.
 * Moreover, zEdge3DClosestFromOrigin() finds coefficients of the linear sum of the closest point,
 * namely, s0 and s1 that satisfy \a closestpoint = s0 \a vert0 + s1 \a vert1. The values are stored
 * where \a s0 and \a s1 point, respectively.
 * \return
 * zEdge3DClosestFromOrigin() returns the distance between the origin and \a closestpoint.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN_PROTOTYPE( 3D );

/*! \brief closest point from a 3D point to a 3D edge.
 *
 * zEdge3DClosest() finds the closest point from a 3D point \a point to a 3D edge \a edge.
 * The result is put into \a closestpoint.
 * When the perpendicular from \a point to \a edge is not on \a edge, it returns the contiguous
 * endpoint of \a edge to \a point.
 * \return
 * zEdge3DClosest() returns the distance between \a point and \a closestpoint.
 * \sa
 * zEdge3DClosestFromOrigin
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CLOSEST_PROTOTYPE( 3D );

/*! \brief contiguous vertix of a 3D edge to a 3D point.
 *
 * zEdge3DContigVert() returns the contiguous vertix of an edge \a edge to a given point \a point.
 * Namely, the value returned has to be either the first or the second vertix of \a edge.
 * If \a distance is not the null pointer, the distance between \a point and the detected contiguous
 * vertex is stored where \a distance points.
 * \return
 * zEdge3DContigVert() returns a pointer to the found vertix.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CONTIG_VERT_PROTOTYPE( 3D );

/*! \brief print a 3D edge.
 *
 * zEdge3DFPrint() prints coordinates of the endpoints of a 3D edge \a edge to the current position
 * of a file \a fp in the following format.
 *
 *  vert: 0 ( x0, y0, z0 )
 *  vert: 1 ( x1, y1, z1 )
 *  vec: ( vx, vy, vz )
 *
 * where vert 0 is the first endpoint, vert 1 is the second and vec is for the path vector.
 * \return
 * zEdge3DFPrint() and zEdge3DPrint() return no values.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_FPRINT_PROTOTYPE( 3D );
#define zEdge3DPrint(edge) zEdge3DFPrint( stdout, (edge) )

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_EDGEXD_DEF_METHOD( 3D )
#endif /* __cplusplus */

/*! \struct zPlane3D
 * \brief 3D plane class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a plane refers to
 * the given passing point by a pointer. Keep the point while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zPlane3D ){
  zVec3D *origin; /*!< original point */
  zVec3D norm;    /*!< normal vector */
#ifdef __cplusplus
  zPlane3D();
  zPlane3D *init();
  zPlane3D *create(const zVec3D *point, const zVec3D *normal);
  zPlane3D *create(const zVec3D *point, const zVec3D &normal);
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  bool pointIsOn(const zVec3D *point, double margin = zTOL) const;
  bool pointIsOn(const zVec3D &point, double margin = zTOL) const;
  double projPoint(const zVec3D *point, zVec3D *projection) const;
  double projPoint(const zVec3D &point, zVec3D *projection) const;
  void fprint(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zPlane3DOrg(plane)        ( (plane)->origin )
#define zPlane3DNorm(plane)       ( &(plane)->norm )

#define zPlane3DSetOrg(plane,org) ( zPlane3DOrg(plane) = (org) )
#define zPlane3DSetNorm(plane,n)  zVec3DNormalize( (n), 0, zPlane3DNorm(plane) )

/*! \brief initialize and create a 3D plane.
 *
 * zPlane3DInit() initializes a 3D plane \a plane as the x-y plane.
 *
 * zPlane3DCreate() creates a 3D plane which is defined by the pass
 * point \a v and the normal vector \a n.
 * \return
 * zPlane3DInit() and zPlane3DCreate() return a pointer \a plane.
 * If the norm of \a n is not larger than zTOL or is NaN, zPlane3DCreate() returns the null pointer.
 * In this case, the normal vector of \a plane is set for the zero vector.
 */
__ZEO_EXPORT zPlane3D *zPlane3DCreate(zPlane3D *plane, const zVec3D *v, const zVec3D *n);
#define zPlane3DInit(plane) zPlane3DCreate( (plane), ZVEC3DZERO, ZVEC3DZ )

/*! \brief distance between a 3D point and a 3D plane.
 *
 * zPlane3DDistFromPoint() calculates the distance between a 3D point \a point and a 3D plane \a plane.
 * \return
 * zPlane3DDistFromPoint() returns the distance between a 3D point \a point and a 3D plane \a plane.
 */
__ZEO_EXPORT double zPlane3DDistFromPoint(const zPlane3D *plane, const zVec3D *point);

/*! \brief check if a 3D point is on a 3D plane.
 *
 * zPlane3DPointIsOn() checks if a point \a point is on a plane \a plane.
 * \a margin is the margin from the exact surface of \a plane. Namely, the distance from \a point
 * to \a plane is shorter than \a margin, zPlane3DPointIsOn() judges \a point as a point on \a plane.
 * \return
 * zPlane3DPointIsOn() returns the true value if \a point is on \a plane, or the false value otherwise.
 */
__ZEO_EXPORT bool zPlane3DPointIsOn(const zPlane3D *plane, const zVec3D *point, double margin);

/*! \brief projection of a 3D point to a 3D plane.
 *
 * zPlane3DProjPoint() calculates the projection point of a 3D point \a v to a 3D plane \a plane.
 * The result is put into the vector pointed by \a cp.
 * \return
 * zPlane3DProjPoint() returns the distance between \a plane and \a v.
 */
__ZEO_EXPORT double zPlane3DProjPoint(const zPlane3D *plane, const zVec3D *v, zVec3D *cp);

/*! \brief print a 3D plane.
 *
 * zPlane3DFPrint() prints information of a 3D plane \a plane out
 * to the current position of the file \a fp in the following format:
 *
 * origin: ( x, y, z )
 * norm:   ( x, y, z )
 *
 * zPlane3DPrint() prints information of the plane \a plane out to
 * the standard out.
 * \return
 * Neither zPlane3DFPrint() nor zPlane3DPrint() return any values.
 */
__ZEO_EXPORT void zPlane3DFPrint(FILE *fp, const zPlane3D *plane);
#define zPlane3DPrint(plane) zPlane3DFPrint( stdout, (plane) )

__END_DECLS

#ifdef __cplusplus
inline zPlane3D::zPlane3D() : origin{ZVEC3DZERO}, norm{0,0,1} {}
inline zPlane3D *zPlane3D::init(){ return zPlane3DInit( this ); }
inline zPlane3D *zPlane3D::create(const zVec3D *point, const zVec3D *normal){ return zPlane3DCreate( this, point, normal ); }
inline zPlane3D *zPlane3D::create(const zVec3D *point, const zVec3D &normal){ return zPlane3DCreate( this, point, &normal ); }
inline double zPlane3D::distanceFromPoint(const zVec3D *point) const { return zPlane3DDistFromPoint( this, point ); }
inline double zPlane3D::distanceFromPoint(const zVec3D &point) const { return zPlane3DDistFromPoint( this, &point ); }
inline bool zPlane3D::pointIsOn(const zVec3D *point, double margin) const { return zPlane3DPointIsOn( this, point, margin ); }
inline bool zPlane3D::pointIsOn(const zVec3D &point, double margin) const { return zPlane3DPointIsOn( this, &point, margin ); }
inline double zPlane3D::projPoint(const zVec3D *point, zVec3D *projection) const { return zPlane3DProjPoint( this, point, projection ); }
inline double zPlane3D::projPoint(const zVec3D &point, zVec3D *projection) const { return zPlane3DProjPoint( this, &point, projection ); }
inline void zPlane3D::fprint(FILE *fp) const { zPlane3DFPrint( fp, this ); }
#endif /* __cplusplus */

/*! \struct zTri3D
 * \brief 3D triangle class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a triangle refers to
 * the given vertices by pointers. Keep the vertices while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zTri3D ){
  zVec3D *v[3]; /*!< vertices */
  zVec3D norm;  /*!< normal vector */
#ifdef __cplusplus
  ZEO_ELEM_TRIXD_DEF_CLASS_METHOD( 3D )
  zTri3D();
  zTri3D *createFlip(const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3);
  zTri3D *flip(zTri3D *dest) const;
  zTri3D *flip(zTri3D &dest) const;
  zTri3D *flip();
  zVec3D *calcNorm();
  bool isDegenerate(double tol = zTOL) const;
  zPlane3D *toPlane3D(zPlane3D *plane) const;
  zPlane3D toPlane3D() const;
  double distanceFromPointToPlane(const zVec3D *point) const;
  double distanceFromPointToPlane(const zVec3D &point) const;
  bool pointIsOnPlane(const zVec3D *point, double margin = zTOL) const;
  bool pointIsOnPlane(const zVec3D &point, double margin = zTOL) const;
  double projPoint(const zVec3D *point, zVec3D *projection) const;
  double projPoint(const zVec3D &point, zVec3D *projection) const;
  double signedClosest(const zVec3D *point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D &point, zVec3D *closestpoint) const;
  double coneVolume(const zVec3D *vert) const;
  double coneVolume(const zVec3D &vert) const;
  zMat3D *coneInertia(double density, zMat3D *inertia) const;
  zVec3D *coneBarycenter(const zVec3D *vert, zVec3D *center) const;
  zVec3D *coneBarycenter(const zVec3D &vert, zVec3D *center) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zTri3DNorm(tri)        ( &(tri)->norm )
#define zTri3DVert(tri,i)      (tri)->v[(i)]
#define zTri3DVertNext(tri,i)  zTri3DVert( tri, ( (i)+1 ) % 3 )

#define zTri3DSetNorm(tri,n)   zVec3DCopy( n, zTri3DNorm(tri) )
#define zTri3DSetVert(tri,i,v) ( zTri3DVert(tri,i) = (v) )

/*! \brief initialize and create a 3D triangle.
 *
 * zTri3DInit() initializes a 3D triangle instance \a tri by setting the three vertices for the null vector.
 *
 * zTri3DCreate() creates a 3D triangle from three vertices \a v1, \a v2 and \a v3.
 * zTri3DCreateFlip() creates a 3D triangle from \a v1, \a v2 and \a v3 in a flipped order of zTri3DCreate().
 * Namely, it is equivalent with zTri3DCreate( v1, v3, v2 ).
 *
 * zTri3DFlip() creates a 3D triangle \a dest by flipping the given triangle \a src.
 * zTri3DFlipDRC() directly flips a 3D triangle \a tri.
 *
 * It allows \a dest to point the same address with \a src. In fact, zTri3DFlipDRC( tri ) is defined as
 * zTri3DRev( tri, tri ).
 * \return
 * zTri3DInit(), zTri3DCreate(), zTri3DCreateFlip(), and zTri3DFlipDRC() return a pointer \a tri.
 * zTri3DCreate() and zTri3DCreateFlip() return the null pointer if the triangle is degenerate (see
 * zTri3DCalcNorm()), where the vertices are set and the normal vector is set for the zero vector.
 *
 * zTri3DFlip() returns a pointer \a dest.
 */
__ZEO_EXPORT zTri3D *zTri3DInit(zTri3D *tri);
__ZEO_EXPORT zTri3D *zTri3DCreate(zTri3D *tri, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3);
__ZEO_EXPORT zTri3D *zTri3DCreateFlip(zTri3D *tri, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3);
__ZEO_EXPORT zTri3D *zTri3DFlip(const zTri3D *src, zTri3D *dest);
#define zTri3DFlipDRC(tri) zTri3DFlip( tri, tri )

/*! \brief copy a 3D triangle. */
#define _zTri3DCopy(src,dest) do{ \
  (dest)->v[0] = (src)->v[0]; \
  (dest)->v[1] = (src)->v[1]; \
  (dest)->v[2] = (src)->v[2]; \
  _zVec3DCopy( &(src)->norm, &(dest)->norm ); \
} while(0)
__ZEO_EXPORT zTri3D *zTri3DCopy(const zTri3D *src, zTri3D *dest);

/*! \brief area and normal vector of a 3D triangle.
 *
 * zTri3DArea() calculates the area of a triangle \a tri.
 *
 * zTri3DCalcNorm() calculates the normal vector of triangle \a tri.
 * The vector is contained by the triangle itself within. One can access
 * the normal vector by calling zTri3DNorm() (see zeo_elem.h).
 * \a tri is regarded as degenerate if the ratio of the minimum height to
 * the longest edge is not larger than zTOL, which does not depend on the
 * size of \a tri. The normal vector of a degenerate triangle is set for
 * the zero vector.
 * \return
 * zTri3DArea() returns the area calculated.
 * zTri3DCalcNorm() returns a pointer to the normal vector, or the null
 * pointer if \a tri is degenerate.
 */
__ZEO_EXPORT double zTri3DArea(const zTri3D *tri);
__ZEO_EXPORT zVec3D *zTri3DCalcNorm(zTri3D *tri);

/*! \brief check if a 3D triangle is degenerate.
 *
 * zTri3DIsDegenerate() checks if a 3D triangle \a tri is degenerate, namely, if its minimum height,
 * which is the height to the longest edge, is not larger than \a tol. Unlike zTri3DCalcNorm(),
 * \a tol is an absolute length.
 * \return
 * zTri3DIsDegenerate() returns the true value if \a tri is degenerate, or the false value otherwise.
 */
__ZEO_EXPORT bool zTri3DIsDegenerate(const zTri3D *tri, double tol);

/*! \brief various centers of a 3D triangle.
 *
 * zTri3DBarycenter(), zTri3DCircumcenter(), zTri3DIncenter() and
 * zTri3DOrthocenter() calculate barycenter, circumcenter, incenter
 * and orthocenter of \a tri, respectively.
 * The result is put into \a c.
 * \return
 * zTri3DBarycenter(), zTri3DCircumcenter(), zTri3DIncenter() and
 * zTri3DOrthocenter() return a pointer \a c.
 * zTri3DCircumcenter() and zTri3DOrthocenter() return the null pointer if \a tri is degenerate.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_BARYCENTER_PROTOTYPE( 3D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_CIRCUMCENTER_PROTOTYPE( 3D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_INCENTER_PROTOTYPE( 3D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_ORTHOCENTER_PROTOTYPE( 3D );

/*! \brief convert a triangle to a plane.
 *
 * zTri3DToPlane3D() converts a given 3D triangle \a tri to an infinite
 * 3D plane \a plane which \a tri is on.
 * \return
 * zTri3DToPlane3D() returns a pointer \a tri.
 */
#define zTri3DToPlane3D(tri,plane) zPlane3DCreate( plane, zTri3DVert(tri,0), zTri3DNorm(tri) )

/*! \brief contiguous vertix of triangle to a point.
 *
 * zTri3DContigVert() returns the contiguous vertix of a triangle \a tri
 * to a given point \a p. Namely, the value returned has to be any of
 * three vertices of \a tri.
 * \return
 * zTri3DContigVert() returns a pointer to the found vertix.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_CONTIG_VERT_PROTOTYPE( 3D );

/*! \brief geometric relation between a 3D point and the identical plane of a 3D triangle.
 *
 * zTri3DDistFromPointToPlane() calculates the signed distance from a 3D point \a point to the identical
 * plane of a 3D triangle \a tri. The result is
 *  - a positive value when \a point is above \a tri (\a point exists in the direction of the normal vector of \a tri),
 *  - a negative value when \a point is below \a tri (\a point exists in the opposite direction of the normal vector
 *    of \a tri),
 *  - zero when \a point is on \a tri.
 * The funciton does not care if the projection point of \a point is inside of \a tri or not, but only
 * calculates the length of the perpendicular from \a point to the identical 3D plae with \a tri.
 *
 * zTri3DPointIsOnPlane() checks if a 3D point \a point is on the identical plane with a 3D triangle \a tri,
 * namely, whether the distance from \a point to the plane is less than a given margin \a margin.
 *
 * zTri3DProjPoint() calculates the projection point of \a point into a triangle \a tri - the footpoint
 * of the perpendicular from \a point to \a tri, and sets it into \a projection.
 * \return
 * zTri3DDistFromPointToPlane() and zTri3DProjPoint() return the signed distance between \a point and \a tri.
 *
 * zTri3DPointIsOnPlane() returns the true value if the signed distance is larger than \a margin.
 * Otherwise, it returns the false value.
 */
__ZEO_EXPORT double zTri3DDistFromPointToPlane(const zTri3D *tri, const zVec3D *point);
__ZEO_EXPORT bool zTri3DPointIsOnPlane(const zTri3D *tri, const zVec3D *point, double margin);
__ZEO_EXPORT double zTri3DProjPoint(const zTri3D *tri, const zVec3D *point, zVec3D *projection);

/*! \brief closest point from a 3D point to a 3D triangle.
 *
 * zTri3DClosestFromOrigin() finds the closest point from the origin to a 3D triangle composed of three
 * 3D points \a vert0, \a vert1, and \a vert2. The result is put into \a closestpoint.
 * When the perpendicular from the origin to the triangle is outside of the area, it returns the closest
 * vertex of \a vert0, \a vert1, and \a vert2 to the origin.
 * Moreover, zTri3DClosestFromOrigin() finds coefficients of the linear sum of the closest point,
 * namely, s0, s1, and s2 that satisfy \a closestpoint = s0 \a vert0 + s1 \a vert1 + s2 \a vert2.
 * The values are stored where \a s0, \a s1, and \a s2 point, respectively.
 * \return
 * zTri3DClosestFromOrigin() returns the distance between the origin and \a closestpoint.
 */
__ZEO_EXPORT double zTri3DClosestFromOrigin(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, double *s0, double *s1, double *s2, zVec3D *closestpoint);

/*! \brief the closest point from a point to a 3D triangle.
 *
 * zTri3DClosest() calculates the closest point on a triangle \a tri from
 * the given point \a v.
 * It sets the point calculated into \a cp.
 * \return
 * zTri3DClosest() returns the distance from \a v to the closest point
 * calculated.
 */
__ZEO_EXPORT double zTri3DClosest(const zTri3D *tri, const zVec3D *point, zVec3D *closestpoint);

/*! \brief destance between a 3D point and a 3D triangle.
 *
 * zTri3DDistFromPoint() calculates the distance from a 3D point \a point to a 3D triangle \a tri, namely
 * the distance between the closest point on \a tri to \a point.
 * \return
 * zTri3DDistFromPoint() returns the distance between \a point and \a tri.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_DIST_FROM_POINT_PROTOTYPE( 3D );

/*! \brief signed closest point to a 3D triangle. */
__ZEO_EXPORT double zTri3DSignedClosest(const zTri3D *tri, const zVec3D *point, zVec3D *closestpoint);
/*! \brief signed distance from a 3D point to a 3D triangle. */
__ZEO_EXPORT double zTri3DSignedDistFromPoint(const zTri3D *tri, const zVec3D *point);

/*! \brief check if a point is inside of a triangle.
 *
 * zTri3DPointIsInside() checks if the given point \a point is inside of a triangle \a tri.
 * Namely, \a point is regarded to be inside if the distance from \a tri is less than \a margin.
 * Since \a tri has no inside area, it returns the false value for a non-positive \a margin.
 * \return
 * zTri3DPointIsInside() returns the true value if \a point is inside of \a tri with a margin \a margin.
 * Otherwise, it returns the false value.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_POINT_IS_INSIDE_PROTOTYPE( 3D );

/*! \brief volume, inertia and barycenter of cone.
 *
 * zTri3DConeVolume() calculates the volume of a cone which consists
 * of a triangle \a tri as the base and a vector \a v as the vertex.
 *
 * zTri3DConeInertia() calculates the inertia tensor of a cone which
 * consists of \a tri and the original point, given its density by
 * \a density. The result is put into a 3x3 matrix \a i.
 *
 * zTri3DConeBarycenter() calculates the barycenter of a cone which
 * consists of \a tri and \a v and sets it into \a c.
 * \return
 * zTri3DConeVolume() returns the volum calculated.
 *
 * zTri3DConeInertia() returns a pointer \a i.
 *
 * zTri3DConeBarycenter() returns a pointer \a c.
 */
__ZEO_EXPORT double zTri3DConeVolume(const zTri3D *tri, const zVec3D *v);
__ZEO_EXPORT zMat3D *zTri3DConeInertia(const zTri3D *tri, double density, zMat3D *i);
__ZEO_EXPORT zVec3D *zTri3DConeBarycenter(const zTri3D *tri, const zVec3D *v, zVec3D *c);

/*! \brief print a 3D triangle.
 *
 * zTri3DFPrint() prints coordinates of the vertices of a 3D triangle
 * \a tri to the current position of a file \a fp in the following format.
 *
 *  vert: 0 ( x0, y0, z0 )
 *  vert: 1 ( x1, y1, z1 )
 *  vert: 2 ( x2, y2, z2 )
 *  norm: ( nx, ny, nz )
 *
 * where vert 0 is the first vertex, vert 1 is the second, vert 2 is
 * the third and norm is for the normal vector.
 * zTri3DPrint() prints the same information of \a tri out to the
 * standard output.
 * \return
 * zTri3DFPrint() and zTri3DPrint() do not return any values.
 */
__ZEO_EXPORT void zTri3DFPrint(FILE *fp, const zTri3D *tri);
#define zTri3DPrint(tri) zTri3DFPrint( stdout, (tri) )

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_TRIXD_DEF_METHOD( 3D )
inline zTri3D::zTri3D() : v{NULL,NULL,NULL} {}
inline zTri3D *zTri3D::createFlip(const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3){ return zTri3DCreateFlip( this, vert1, vert2, vert3 ); }
inline zTri3D *zTri3D::flip(zTri3D *dest) const { return zTri3DFlip( this, dest ); }
inline zTri3D *zTri3D::flip(zTri3D &dest) const { return zTri3DFlip( this, &dest ); }
inline zTri3D *zTri3D::flip(){ return zTri3DFlipDRC( this ); }
inline zVec3D *zTri3D::calcNorm(){ return zTri3DCalcNorm( this ); }
inline bool zTri3D::isDegenerate(double tol) const { return zTri3DIsDegenerate( this, tol ); }
inline zPlane3D *zTri3D::toPlane3D(zPlane3D *plane) const { return zTri3DToPlane3D( this, plane ); }
inline zPlane3D zTri3D::toPlane3D() const { zPlane3D plane; zTri3DToPlane3D( this, &plane ); return plane; }
inline double zTri3D::distanceFromPointToPlane(const zVec3D *point) const { return zTri3DDistFromPointToPlane( this, point ); }
inline double zTri3D::distanceFromPointToPlane(const zVec3D &point) const { return zTri3DDistFromPointToPlane( this, &point ); }
inline bool zTri3D::pointIsOnPlane(const zVec3D *point, double margin) const { return zTri3DPointIsOnPlane( this, point, margin ); }
inline bool zTri3D::pointIsOnPlane(const zVec3D &point, double margin) const { return zTri3DPointIsOnPlane( this, &point, margin ); }
inline double zTri3D::projPoint(const zVec3D *point, zVec3D *projection) const { return zTri3DProjPoint( this, point, projection ); }
inline double zTri3D::projPoint(const zVec3D &point, zVec3D *projection) const { return zTri3DProjPoint( this, &point, projection ); }
inline double zTri3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zTri3DSignedClosest( this, point, closestpoint ); }
inline double zTri3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zTri3DSignedClosest( this, &point, closestpoint ); }
inline double zTri3D::coneVolume(const zVec3D *vert) const { return zTri3DConeVolume( this, vert ); }
inline double zTri3D::coneVolume(const zVec3D &vert) const { return zTri3DConeVolume( this, &vert ); }
inline zMat3D *zTri3D::coneInertia(double density, zMat3D *inertia) const { return zTri3DConeInertia( this, density, inertia ); }
inline zVec3D *zTri3D::coneBarycenter(const zVec3D *vert, zVec3D *center) const { return zTri3DConeBarycenter( this, vert, center ); }
inline zVec3D *zTri3D::coneBarycenter(const zVec3D &vert, zVec3D *center) const { return zTri3DConeBarycenter( this, &vert, center ); }
#endif /* __cplusplus */

/*! \struct zTri3DArray
 * \brief array class of 3D triangles.
 */
ZEDA_DEF_ARRAY_CLASS( zTri3DArray, zTri3D );

/*! \struct zTetra3D
 * \brief 3D tetrahedron class.
 *
 * The i-th face of a tetrahedron is the one opposite to the i-th vertex. The orientation of a
 * tetrahedron is positive if the vertex 3 is in front of the triangle made of the vertices 0, 1 and 2.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a tetrahedron refers to
 * the given vertices by pointers. Keep the vertices while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zTetra3D ){
  zVec3D *v[4]; /*!< vertices */
#ifdef __cplusplus
  zTetra3D();
  zTetra3D *init();
  zTetra3D *create(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3);
  zVec3D *vert(int i) const;
  zTri3D *face(int i, zTri3D *tri) const;
  zTri3D *face(int i, zTri3D &tri) const;
  zTri3D face(int i) const;
  double signedVolume() const;
  double volume() const;
  bool isDegenerate(double tol = zTOL) const;
  zVec3D *barycenter(zVec3D *center) const;
  zVec3D barycenter() const;
  zVec3D *circumcenter(zVec3D *center) const;
  zVec3D circumcenter() const;
  zVec3D *incenter(zVec3D *center) const;
  zVec3D incenter() const;
  zVec3D *contigVert(const zVec3D *point, double *distance = NULL) const;
  zVec3D *contigVert(const zVec3D &point, double *distance = NULL) const;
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
  zMat3D *baryInertiaMass(double mass, zMat3D *inertia) const;
  zMat3D *baryInertia(double density, zMat3D *inertia) const;
  void fprint(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zTetra3DVert(tetra,i)      (tetra)->v[(i)]
#define zTetra3DSetVert(tetra,i,p) ( zTetra3DVert(tetra,i) = (p) )

/*! \brief initialize, create and copy a 3D tetrahedron.
 *
 * zTetra3DInit() initializes a 3D tetrahedron \a tetra by setting the four vertices for the null pointer.
 *
 * zTetra3DCreate() creates a 3D tetrahedron \a tetra from four vertices \a v0, \a v1, \a v2 and \a v3.
 * Neither the orientation nor the degeneracy of the tetrahedron is checked.
 *
 * zTetra3DCopy() copies a 3D tetrahedron \a src to \a dest.
 * \return
 * zTetra3DInit() and zTetra3DCreate() return a pointer \a tetra. zTetra3DCopy() returns a pointer \a dest.
 */
__ZEO_EXPORT zTetra3D *zTetra3DInit(zTetra3D *tetra);
__ZEO_EXPORT zTetra3D *zTetra3DCreate(zTetra3D *tetra, const zVec3D *v0, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3);
#define _zTetra3DCopy(src,dest) do{ \
  (dest)->v[0] = (src)->v[0]; \
  (dest)->v[1] = (src)->v[1]; \
  (dest)->v[2] = (src)->v[2]; \
  (dest)->v[3] = (src)->v[3]; \
} while(0)
__ZEO_EXPORT zTetra3D *zTetra3DCopy(const zTetra3D *src, zTetra3D *dest);

/*! \brief face of a 3D tetrahedron.
 *
 * zTetra3DFace() creates a 3D triangle \a face as the \a i th face of a 3D tetrahedron \a tetra,
 * which is opposite to the \a i th vertex. The vertices of the faces 0, 1, 2 and 3 are ( 1, 2, 3 ),
 * ( 0, 3, 2 ), ( 0, 1, 3 ) and ( 0, 2, 1 ), respectively, so that they direct outward if the
 * orientation of \a tetra is positive, and inward if it is negative.
 * \return
 * zTetra3DFace() returns a pointer \a face. If the face is degenerate, it returns the null pointer in
 * the same way with zTri3DCreate().
 */
__ZEO_EXPORT zTri3D *zTetra3DFace(const zTetra3D *tetra, int i, zTri3D *face);

/*! \brief volume of a 3D tetrahedron.
 *
 * zTetra3DSignedVolume() calculates the signed volume of a 3D tetrahedron \a tetra.
 *
 * zTetra3DVolume() calculates the volume of \a tetra.
 * \return
 * zTetra3DSignedVolume() returns the volume, which is negative if the orientation of \a tetra is negative.
 * zTetra3DVolume() returns the volume, which is not negative regardless of the orientation.
 */
__ZEO_EXPORT double zTetra3DSignedVolume(const zTetra3D *tetra);
__ZEO_EXPORT double zTetra3DVolume(const zTetra3D *tetra);

/*! \brief check if a 3D tetrahedron is degenerate.
 *
 * zTetra3DIsDegenerate() checks if a 3D tetrahedron \a tetra is degenerate, namely, if its minimum
 * height is not larger than \a tol, which is an absolute length.
 * \return
 * zTetra3DIsDegenerate() returns the true value if \a tetra is degenerate, or the false value otherwise.
 */
__ZEO_EXPORT bool zTetra3DIsDegenerate(const zTetra3D *tetra, double tol);

/*! \brief various centers of a 3D tetrahedron.
 *
 * zTetra3DBarycenter(), zTetra3DCircumcenter() and zTetra3DIncenter() calculate the barycenter, the
 * circumcenter and the incenter of a 3D tetrahedron \a tetra, respectively. The result is put into \a c.
 * \return
 * zTetra3DBarycenter(), zTetra3DCircumcenter() and zTetra3DIncenter() return a pointer \a c.
 * zTetra3DCircumcenter() returns the null pointer if six times the volume of \a tetra is not larger
 * than the product of the lengths of the three edges from the vertex 0 and zTOL.
 * zTetra3DIncenter() returns the null pointer if the areas of all faces are zero.
 */
__ZEO_EXPORT zVec3D *zTetra3DBarycenter(const zTetra3D *tetra, zVec3D *c);
__ZEO_EXPORT zVec3D *zTetra3DCircumcenter(const zTetra3D *tetra, zVec3D *c);
__ZEO_EXPORT zVec3D *zTetra3DIncenter(const zTetra3D *tetra, zVec3D *c);

/*! \brief contiguous vertex of a 3D tetrahedron to a 3D point.
 *
 * zTetra3DContigVert() finds the closest vertex of a 3D tetrahedron \a tetra to a 3D point \a point.
 * The distance between them is put into \a d, unless it is the null pointer.
 * \return
 * zTetra3DContigVert() returns a pointer to the found vertex.
 */
__ZEO_EXPORT zVec3D *zTetra3DContigVert(const zTetra3D *tetra, const zVec3D *point, double *d);

/*! \brief closest point on a tetrahedron composed by four given 3D points to the origin. */
__ZEO_EXPORT double zTetra3DClosestFromOrigin(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3, double *s0, double *s1, double *s2, double *s3, zVec3D *closestpoint);

/*! \brief distance from a 3D point to a 3D tetrahedron.
 *
 * zTetra3DClosest() calculates the closest point on a 3D tetrahedron \a tetra to a 3D point \a point,
 * and puts it into \a closestpoint. If \a point is inside of \a tetra, it is copied to \a closestpoint.
 *
 * zTetra3DSignedClosest() calculates the closest point on the surface of \a tetra to \a point, and puts
 * it into \a closestpoint, even if \a point is inside of \a tetra.
 *
 * zTetra3DDistFromPoint() and zTetra3DSignedDistFromPoint() calculate only the distances.
 *
 * zTetra3DPointIsInside() checks if \a point is inside of \a tetra, namely, if the signed distance
 * between them is less than \a margin.
 *
 * The results do not depend on the orientation of \a tetra.
 * \return
 * zTetra3DClosest() and zTetra3DDistFromPoint() return the distance from \a point to \a tetra, which is
 * zero if \a point is inside of \a tetra.
 * zTetra3DSignedClosest() and zTetra3DSignedDistFromPoint() return the signed distance, which is
 * negative if \a point is inside of \a tetra.
 * zTetra3DPointIsInside() returns the true value if \a point is inside of \a tetra, or the false value
 * otherwise.
 */
__ZEO_EXPORT double zTetra3DClosest(const zTetra3D *tetra, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zTetra3DSignedClosest(const zTetra3D *tetra, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zTetra3DDistFromPoint(const zTetra3D *tetra, const zVec3D *point);
__ZEO_EXPORT double zTetra3DSignedDistFromPoint(const zTetra3D *tetra, const zVec3D *point);
__ZEO_EXPORT bool zTetra3DPointIsInside(const zTetra3D *tetra, const zVec3D *point, double margin);

/*! \brief inertia tensor of a 3D tetrahedron about its barycenter.
 *
 * zTetra3DBaryInertiaMass() and zTetra3DBaryInertia() calculate the inertia tensor of a 3D tetrahedron
 * \a tetra about its barycenter from the mass \a mass and the density \a density, respectively. The
 * result is put into \a inertia.
 * \return
 * zTetra3DBaryInertiaMass() and zTetra3DBaryInertia() return a pointer \a inertia.
 */
__ZEO_EXPORT zMat3D *zTetra3DBaryInertiaMass(const zTetra3D *tetra, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zTetra3DBaryInertia(const zTetra3D *tetra, double density, zMat3D *inertia);

/*! \brief print the vertices of a 3D tetrahedron to the current position of a file or to the standard output. */
__ZEO_EXPORT void zTetra3DFPrint(FILE *fp, const zTetra3D *tetra);
#define zTetra3DPrint(tetra) zTetra3DFPrint( stdout, (tetra) )

__END_DECLS

#ifdef __cplusplus
inline zTetra3D::zTetra3D() : v{NULL,NULL,NULL,NULL} {}
inline zTetra3D *zTetra3D::init(){ return zTetra3DInit( this ); }
inline zTetra3D *zTetra3D::create(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3){ return zTetra3DCreate( this, vert0, vert1, vert2, vert3 ); }
inline zVec3D *zTetra3D::vert(int i) const { return zTetra3DVert( this, i ); }
inline zTri3D *zTetra3D::face(int i, zTri3D *tri) const { return zTetra3DFace( this, i, tri ); }
inline zTri3D *zTetra3D::face(int i, zTri3D &tri) const { return zTetra3DFace( this, i, &tri ); }
inline zTri3D zTetra3D::face(int i) const { zTri3D tri; zTetra3DFace( this, i, &tri ); return tri; }
inline double zTetra3D::signedVolume() const { return zTetra3DSignedVolume( this ); }
inline double zTetra3D::volume() const { return zTetra3DVolume( this ); }
inline bool zTetra3D::isDegenerate(double tol) const { return zTetra3DIsDegenerate( this, tol ); }
inline zVec3D *zTetra3D::barycenter(zVec3D *center) const { return zTetra3DBarycenter( this, center ); }
inline zVec3D zTetra3D::barycenter() const { zVec3D center; zTetra3DBarycenter( this, &center ); return center; }
inline zVec3D *zTetra3D::circumcenter(zVec3D *center) const { return zTetra3DCircumcenter( this, center ); }
inline zVec3D zTetra3D::circumcenter() const { zVec3D center; zTetra3DCircumcenter( this, &center ); return center; }
inline zVec3D *zTetra3D::incenter(zVec3D *center) const { return zTetra3DIncenter( this, center ); }
inline zVec3D zTetra3D::incenter() const { zVec3D center; zTetra3DIncenter( this, &center ); return center; }
inline zVec3D *zTetra3D::contigVert(const zVec3D *point, double *distance) const { return zTetra3DContigVert( this, point, distance ); }
inline zVec3D *zTetra3D::contigVert(const zVec3D &point, double *distance) const { return zTetra3DContigVert( this, &point, distance ); }
inline double zTetra3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zTetra3DClosest( this, point, closestpoint ); }
inline double zTetra3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zTetra3DClosest( this, &point, closestpoint ); }
inline double zTetra3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zTetra3DSignedClosest( this, point, closestpoint ); }
inline double zTetra3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zTetra3DSignedClosest( this, &point, closestpoint ); }
inline double zTetra3D::distanceFromPoint(const zVec3D *point) const { return zTetra3DDistFromPoint( this, point ); }
inline double zTetra3D::distanceFromPoint(const zVec3D &point) const { return zTetra3DDistFromPoint( this, &point ); }
inline double zTetra3D::signedDistanceFromPoint(const zVec3D *point) const { return zTetra3DSignedDistFromPoint( this, point ); }
inline double zTetra3D::signedDistanceFromPoint(const zVec3D &point) const { return zTetra3DSignedDistFromPoint( this, &point ); }
inline bool zTetra3D::pointIsInside(const zVec3D *point, double margin) const { return zTetra3DPointIsInside( this, point, margin ); }
inline bool zTetra3D::pointIsInside(const zVec3D &point, double margin) const { return zTetra3DPointIsInside( this, &point, margin ); }
inline zMat3D *zTetra3D::baryInertiaMass(double mass, zMat3D *inertia) const { return zTetra3DBaryInertiaMass( this, mass, inertia ); }
inline zMat3D *zTetra3D::baryInertia(double density, zMat3D *inertia) const { return zTetra3DBaryInertia( this, density, inertia ); }
inline void zTetra3D::fprint(FILE *fp) const { zTetra3DFPrint( fp, this ); }
#endif /* __cplusplus */

#include <zeo/zeo_elem3d_box.h>    /* 3D box */
#include <zeo/zeo_elem3d_sphere.h> /* 3D sphere */

#include <zeo/zeo_elem3d_list.h> /* 3D shape element list */

#endif /* __ZEO_ELEM3D_H__ */
