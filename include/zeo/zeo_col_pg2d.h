/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_pg2d - collision checking: polygons.
 */

#ifndef __ZEO_COL_PG2D_H__
#define __ZEO_COL_PG2D_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief intersection of two convex polygons.
 *
 * zIntersectPG2D() computes the intersection of two convex polygons \a pg1 and \a pg2 based on a
 * two-dimensional version of Muller-Preparata's algorithm:
 *   D. E. Muller and F. P. Preparata, Finding the Intersection of Two Convex Polyhedra, Theoretical
 *   Computer Science, 7(2):217-236, 1978.
 * The resultant polygon is put into \a pgcol. Its vertices are in counterclockwise order, and its
 * faces are triangles that fan out from the first vertex (see zVec2DDataConvexHull()).
 * The vertices of \a pg1 and \a pg2 have to be in order along their boundaries, either clockwise or
 * counterclockwise. Their faces are not referred.
 *
 * zIntersectPG2DStatus() computes the intersection of \a pg1 and \a pg2 in the same way with
 * zIntersectPG2D(), and tells the status of the intersection as follows.
 *  - ZEO_INTERSECT_SOLID: the intersection has an area. It is put into \a pgcol.
 *  - ZEO_INTERSECT_DEGENERATE: the polygons touch each other at a vertex or an edge within the
 *    tolerance, namely, the distance between them is less than zTOL times the size of the polygons
 *    (the maximum distance of their vertices from their centroid), and the radius of the largest
 *    disk inscribed in the intersection is not larger than it. It is also the case if either of
 *    the polygons is a segment or a point. \a pgcol is empty.
 *  - ZEO_INTERSECT_EMPTY: the polygons are apart from each other, namely, the distance between them
 *    is not less than zTOL times the size of the polygons. \a pgcol is empty.
 *  - ZEO_INTERSECT_FAILURE: the computation fails, e.g., in allocating memory. \a pgcol is empty.
 * \return
 * zIntersectPG2D() returns a pointer \a pgcol if the intersection has an area. If the polygons do not
 * intersect, the intersection is degenerate, or the computation fails, the null pointer is returned.
 *
 * zIntersectPG2DStatus() returns the status of the intersection.
 * \sa
 * zIntersectPH3D, zIntersectPH3DStatus
 */
__ZEO_EXPORT zPG2D *zIntersectPG2D(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol);
__ZEO_EXPORT zIntersectStatus zIntersectPG2DStatus(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zeo { namespace col {
inline zPG2D *intersect(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol){ pgcol->destroy(); return zIntersectPG2D( pg1, pg2, pgcol ); }
inline zIntersectStatus intersectStatus(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol){ pgcol->destroy(); return zIntersectPG2DStatus( pg1, pg2, pgcol ); }
} } /* namespace zeo::col */
#endif /* __cplusplus */

#endif /* __ZEO_COL_PG2D_H__ */
