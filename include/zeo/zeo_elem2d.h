/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem2d - 2D shape element.
 */

#ifndef __ZEO_ELEM2D_H__
#define __ZEO_ELEM2D_H__

#include <zeo/zeo_mat2d.h>
#include <zeo/zeo_elemxd.h>

/*! \struct zLine2D
 * \brief 2D line class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a line refers to
 * the given passing point by a pointer. Keep the point while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zLine2D ){
  ZEO_ELEM_LINEXD_DEF_PROPERTY( 2D )
#ifdef __cplusplus
  ZEO_ELEM_LINEXD_DEF_CLASS_METHOD( 2D )
  zVec2D *intersect(const zLine2D *line, zVec2D *intersection) const;
  zVec2D *intersect(const zLine2D &line, zVec2D *intersection) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zLine2DOrg(line)       zLineXDOrg( 2D, line )
#define zLine2DDir(line)       zLineXDDir( 2D, line )
#define zLine2DSetOrg(line,p)  zLineXDSetOrg( 2D, line, p )
#define zLine2DSetDir(line,d)  zLineXDSetDir( 2D, line, d )

/*! \brief initialize a 2D line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_INIT_PROTOTYPE( 2D );
/*! \brief create a 2D line from a point and a direction vector. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_CREATE_PROTOTYPE( 2D );
/*! \brief create a 2D line from two passing points. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_CREATE_TWOPOINT_PROTOTYPE( 2D );
/*! \brief a 2D point on a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_POINT_PROTOTYPE( 2D );
/*! \brief projection of a 2D point onto a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_PROJ_POINT_PROTOTYPE( 2D );
/*! \brief distance from a 2D point to a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_DIST_FROM_POINT_PROTOTYPE( 2D );
/*! \brief check if a 2D point is on a line. */
__ZEO_EXPORT ZEO_ELEM_LINEXD_POINT_IS_ON_PROTOTYPE( 2D );

/*! \brief the intersection of two 2D lines. */
__ZEO_EXPORT zVec2D *zIntersectLine2D(const zLine2D *line1, const zLine2D *line2, zVec2D *intersection);

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_LINEXD_DEF_METHOD( 2D )
inline zVec2D *zLine2D::intersect(const zLine2D *line, zVec2D *intersection) const { return zIntersectLine2D( this, line, intersection ); }
inline zVec2D *zLine2D::intersect(const zLine2D &line, zVec2D *intersection) const { return zIntersectLine2D( this, &line, intersection ); }
#endif /* __cplusplus */

/*! \struct zEdge2D
 * \brief 2D edge class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that an edge refers to
 * the given vertices by pointers. Keep the vertices while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zEdge2D ){
  ZEO_ELEM_EDGEXD_DEF_PROPERTY( 2D )
#ifdef __cplusplus
  ZEO_ELEM_EDGEXD_DEF_CLASS_METHOD( 2D )
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zEdge2DVert(edge,i)        zEdgeXDVert( 2D, edge, i )
#define zEdge2DVec(edge)           zEdgeXDVec( 2D, edge )

#define zEdge2DSetVert(edge,i,ptr) zEdgeXDSetVert( 2D, edge, i, ptr )
#define zEdge2DSetVec(edge,v)      zEdgeXDSetVec( 2D, edge, v )

/*! \brief initialize and create of a 2D edge.
 *
 * zEdge2DInit() initializes an edge \a e, setting both endpoints for
 * the null vectors.
 *
 * zEdge2DCreate() creates a edge from two endpoints \a v1 and \a v2.
 * \return
 * Each of zEdge2DInit() and zEdge2DCreate() returns a pointer \a e.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_INIT_PROTOTYPE( 2D );
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CREATE_PROTOTYPE( 2D );

/*! \brief path vector of a 2D edge.
 *
 * zEdge2DCalcVec() calculates the path vector from the first endpoint
 * to the second of an edge \a e. The vector is contained by the edge
 * itself within. One can access the path vector by calling zEdge2DVec().
 * \return
 * zEdge2DCalcVec() returns the pointer to the path vector.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CALC_VEC_PROTOTYPE( 2D );

/*! \brief length of a 2D edge. */
#define zEdge2DLen(edge)     ZEO_ELEM_EDGEXD_LEN( 2D, edge )
/*! \brief unit direction vector of a 2D edge. */
#define zEdge2DDir(edge,dir) ZEO_ELEM_EDGEXD_DIR( 2D, edge, dir )

/*! \brief check if a point is on a 2D edge. */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_POINT_IS_ON_PROTOTYPE( 2D );

/*! \brief distance between a point and a 2D edge.
 *
 * zEdge2DDistFromPoint() calculates the distance from a point \a point to an edge \a edge, namely,
 * the distance from \a point to the closest point on \a edge. When the perpendicular from \a point
 * to \a edge is not on \a edge, it is the distance to the contiguous endpoint of \a edge.
 * \return
 * zEdge2DDistFromPoint() returns the distance between \a point and \a edge.
 * \sa
 * zEdge2DClosest
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_DIST_FROM_POINT_PROTOTYPE( 2D );

/*! \brief closest point from a 2D point to a 2D edge.
 *
 * zEdge2DClosestFromOrigin() finds the closest point from the origin to a 2D edge composed of two
 * 2D points \a vert0 and \a vert1. The result is put into \a closestpoint.
 * When the perpendicular from the origin to the edge is not in the edge span, it returns the closest
 * point of \a vert0 and \a vert1 to the origin.
 * Moreover, zEdge2DClosestFromOrigin() finds coefficients of the linear sum of the closest point,
 * namely, s0 and s1 that satisfy \a closestpoint = s0 \a vert0 + s1 \a vert1. The values are stored
 * where \a s0 and \a s1 point, respectively.
 * \return
 * zEdge3DClosestFromOrigin() returns the distance between the origin and \a closestpoint.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN_PROTOTYPE( 2D );

/*! \brief closest point from a 2D point to a 2D edge.
 *
 * zEdge2DClosest() finds the closest point from a 2D point \a point to a 2D edge \a edge.
 * The result is put into \a closestpoint.
 * When the perpendicular from \a point to \a edge is not on \a edge, it returns the contiguous
 * endpoint of \a edge to \a point.
 * \return
 * zEdge3DClosest() returns the distance between \a point and \a closestpoint.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CLOSEST_PROTOTYPE( 2D );

/*! \brief contiguous vertix of a 2D edge to a point.
 *
 * zEdge2DContigVert() returns the contiguous vertix of an edge \a edge to a given point \a point.
 * Namely, the value returned has to be either the first or the second vertix of \a edge.
 * If \a distance is not the null pointer, the distance between \a point and the detected contiguous
 * vertex is stored where \a distance points.
 * \return
 * zEdge2DContigVert() returns a pointer to the found vertix.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_CONTIG_VERT_PROTOTYPE( 2D );

/*! \brief print a 2D edge.
 *
 * zEdge2DFPrint() prints coordinates of the endpoints of a 2D edge \a edge to the current position
 * of a file \a fp in the following format.
 *
 *  vert: 0 ( x0, y0, z0 )
 *  vert: 1 ( x1, y1, z1 )
 *  vec: ( vx, vy, vz )
 *
 * where vert 0 is the first endpoint, vert 1 is the second and vec is for the path vector.
 * \return
 * zEdge2DFPrint() and zEdge2DPrint() return no values.
 */
__ZEO_EXPORT ZEO_ELEM_EDGEXD_FPRINT_PROTOTYPE( 2D );
#define zEdge2DPrint(edge) zEdge2DFPrint( stdout, (edge) )

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_EDGEXD_DEF_METHOD( 2D )
#endif /* __cplusplus */

/*! \struct zTri2D
 * \brief 2D triangle class.
 *
 * In C++, the methods do the same with the corresponding functions. Note that a triangle refers to
 * the given vertices by pointers. Keep the vertices while it is used.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zTri2D ){
  zVec2D *v[3]; /*!< \brief vertices */
#ifdef __cplusplus
  ZEO_ELEM_TRIXD_DEF_CLASS_METHOD( 2D )
  zTri2D();
  double signedArea() const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zTri2DVert(tri,i)      (tri)->v[(i)]
#define zTri2DSetVert(tri,i,v) ( zTri2DVert(tri,i) = (v) )

#define zTri2DVertNext(tri,i)  zTri2DVert( tri, ( (i)+1 ) % 3 )

/*! \brief initialize and create 2D triangle.
 *
 * zTri2DInit() initializes a triangle instance \a tri, setting three
 * vertices for the null vector.
 *
 * zTri2DCreate() creates a triangle from three vertices \a v1, \a v2
 * and \a v3.
 * \return
 * zTri2DInit() and zTri2DCreate() return a pointer \a tri.
 */
__ZEO_EXPORT zTri2D *zTri2DCreate(zTri2D *tri, const zVec2D *v1, const zVec2D *v2, const zVec2D *v3);
#define zTri2DInit(t) zTri2DCreate( t, NULL, NULL, NULL )

/*! \brief area of a 2D triangle.
 *
 * zTri2DSignedArea() calculates the signed area of a triangle \a tri, which is positive if the
 * vertices are in counterclockwise order, and negative if clockwise.
 *
 * zTri2DArea() calculates the area of a triangle \a tri.
 * \return
 * zTri2DSignedArea() returns the signed area calculated.
 *
 * zTri2DArea() returns the area calculated, which is not negative regardless of the order of the
 * vertices.
 */
__ZEO_EXPORT double zTri2DSignedArea(const zTri2D *tri);
__ZEO_EXPORT double zTri2DArea(const zTri2D *tri);

/*! \brief various centers of a 2D triangle.
 *
 * zTri2DBarycenter(), zTri2DCircumcenter(), zTri2DIncenter() and
 * zTri2DOrthocenter() calculate barycenter, circumcenter, incenter
 * and orthocenter of \a tri, respectively.
 * The result is put into \a c.
 * \return
 * zTri2DBarycenter(), zTri2DCircumcenter(), zTri2DIncenter() and
 * zTri2DOrthocenter() return a pointer \a c.
 * zTri2DCircumcenter() and zTri2DOrthocenter() return the null pointer if \a tri is degenerate.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_BARYCENTER_PROTOTYPE( 2D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_CIRCUMCENTER_PROTOTYPE( 2D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_INCENTER_PROTOTYPE( 2D );
__ZEO_EXPORT ZEO_ELEM_TRIXD_ORTHOCENTER_PROTOTYPE( 2D );

/*! \brief contiguous vertix of triangle to a point.
 *
 * zTri2DContigVert() returns the contiguous vertix of a triangle \a tri
 * to a given point \a p. Namely, the value returned has to be any of
 * three vertices of \a tri.
 * \return
 * zTri2DContigVert() returns a pointer to the found vertix.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_CONTIG_VERT_PROTOTYPE( 2D );

/*! \brief closest point from a 2D point to a 2D triangle.
 *
 * zTri2DClosestFromOrigin() finds the closest point from the origin to a 2D triangle composed of three
 * 2D points \a vert0, \a vert1, and \a vert2. The result is put into \a closestpoint.
 * When the perpendicular from the origin to the triangle is outside of the area, it returns the closest
 * vertex of \a vert0, \a vert1, and \a vert2 to the origin.
 * Moreover, zTri2DClosestFromOrigin() finds coefficients of the linear sum of the closest point,
 * namely, s0, s1, and s2 that satisfy \a closestpoint = s0 \a vert0 + s1 \a vert1 + s2 \a vert2.
 * The values are stored where \a s0, \a s1, and \a s2 point, respectively.
 * \return
 * zTri3DClosestFromOrigin() returns the distance between the origin and \a closestpoint.
 */
__ZEO_EXPORT double zTri2DClosestFromOrigin(const zVec2D *vert0, const zVec2D *vert1, const zVec2D *vert2, double *s0, double *s1, double *s2, zVec2D *closestpoint);

/*! \brief the closest point from a point to a 2D triangle.
 *
 * zTri2DClosest() calculates the closest point on a triangle \a tri from
 * the given point \a v.
 * It sets the point calculated into \a cp.
 * \return
 * zTri2DClosest() returns the distance from \a v to the closest point
 * calculated.
 */
__ZEO_EXPORT double zTri2DClosest(const zTri2D *tri, const zVec2D *point, zVec2D *closestpoint);

/*! \brief destance between a 2D point and a 2D triangle.
 *
 * zTri2DDistFromPoint() calculates the distance from a 2D point \a v to a 2D triangle \a tri, namely
 * the distance between the closest point on \a tri to \a v.
 * \return
 * zTri2DDistFromPoint() returns the distance between \a v and \a tri.
 */
__ZEO_EXPORT ZEO_ELEM_TRIXD_DIST_FROM_POINT_PROTOTYPE( 2D );

/*! \brief signed distance from a point to a triangle and inside check.
 *
 * zTri2DSignedDistFromPoint() calculates the signed distance from a 2D point \a point to a 2D
 * triangle \a tri, which is negative if \a point is inside of \a tri.
 *
 * zTri2DPointIsInside() checks if \a point is inside of \a tri. \a margin is a margin of the inside
 * area outward from the boundary of \a tri. Namely, \a point is regarded to be inside if the signed
 * distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zTri2DSignedDistFromPoint() returns the signed distance from \a point to \a tri.
 *
 * zTri2DPointIsInside() returns the true value if \a point is inside of \a tri with a margin \a margin.
 * Otherwise, the false value is returned.
 */
__ZEO_EXPORT double zTri2DSignedDistFromPoint(const zTri2D *tri, const zVec2D *point);
__ZEO_EXPORT ZEO_ELEM_TRIXD_POINT_IS_INSIDE_PROTOTYPE( 2D );

/*! \brief print a 2D triangle.
 *
 * zTri2DFPrint() prints coordinates of the vertices of a 2D triangle
 * \a tri to the current position of a file \a fp in the following format.
 *
 *  vert: 0 ( x0, y0 )
 *  vert: 1 ( x1, y1 )
 *  vert: 2 ( x2, y2 )
 *
 * zTri2DPrint() prints the same information of \a tri out to the
 * standard output.
 * \return
 * zTri2DFPrint() and zTri2DPrint() do not return any values.
 */
__ZEO_EXPORT void zTri2DFPrint(FILE *fp, const zTri2D *tri);
#define zTri2DPrint(tri) zTri2DFPrint( stdout, (tri) )

__END_DECLS

#ifdef __cplusplus
ZEO_ELEM_TRIXD_DEF_METHOD( 2D )
inline zTri2D::zTri2D() : v{NULL,NULL,NULL} {}
inline double zTri2D::signedArea() const { return zTri2DSignedArea( this ); }
#endif /* __cplusplus */

/*! \struct zTri2DArray
 * \brief array class of 2D triangles.
 */
ZEDA_DEF_ARRAY_CLASS( zTri2DArray, zTri2D );

#include <zeo/zeo_elem2d_box.h>  /* 2D box */
#include <zeo/zeo_elem2d_disk.h> /* 2D disk */

#endif /* __ZEO_ELEM2D_H__ */
