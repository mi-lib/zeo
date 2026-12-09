/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_ph - collision checking: polyhedra.
 */

#ifndef __ZEO_COL_PH_H__
#define __ZEO_COL_PH_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief check if two polyhedra are in collision with each other.
 *
 * zColChkPH3D() checks if the convex hulls of two polyhedra \a ph1 and \a ph2 are in collision
 * with each other within a margin \a margin (see zeo_col.h). Namely, \a ph1 and \a ph2 are regarded
 * as convex. If they intersect and \a margin is negative, the penetration depth is computed by the
 * expanding polytope algorithm in the same way with zGJKDepth(), which is heavier than zGJK(). The
 * pair of the closest points of them, or a point in the intersection of them if they intersect, is
 * put into \a p1 and \a p2 (see zGJK()).
 * The null pointer can be given for \a p1 and \a p2.
 * \return
 * zColChkPH3D() returns the true value if \a ph1 and \a ph2 are in collision with each other.
 * Otherwise, it returns the false value.
 */
__ZEO_EXPORT bool zColChkPH3D(zPH3D *ph1, zPH3D *ph2, double margin, zVec3D *p1, zVec3D *p2);

/*! \brief intersection of two convex polyhedra.
 *
 * zIntersectPH3D() computes the intersection of two convex polyhedra \a ph1 and \a ph2 based on
 * Muller-Preparata's algorithm:
 *   D. E. Muller and F. P. Preparata, Finding the Intersection of Two Convex Polyhedra, Theoretical
 *   Computer Science, 7(2):217-236, 1978.
 * The resultant polyhedron is put into \a phcol.
 * \a ph1 and \a ph2 have to be convex, and the normal vectors of their faces have to direct outward.
 * If not, anything might happen.
 * \notes
 * This is a textbook implementation of the algorithm, which is kept for education and as a baseline
 * of comparison. It is slower and less accurate than zCC3DIntersect(), which is recommended in
 * practical uses; a vertex of the input polyhedra shared by more than three faces makes the convex
 * hull in the dual space degenerate, so that the computation takes time and the resultant
 * polyhedron may have vertices very close to each other.
 *
 * zIntersectPH3DStatus() computes the intersection of \a ph1 and \a ph2 in the same way with
 * zIntersectPH3D(), and tells the status of the intersection as follows.
 *  - ZEO_INTERSECT_SOLID: the intersection has a volume. It is put into \a phcol.
 *  - ZEO_INTERSECT_DEGENERATE: the polyhedra touch each other at a vertex, an edge or a face within
 *    the tolerance, namely, the distance between them is less than zTOL times the size of the
 *    polyhedra (the maximum distance of their vertices from their centroid), and the radius of the
 *    largest ball inscribed in the intersection is not larger than it. It is also the case if either
 *    of the polyhedra is flat, e.g., a planar polygon. \a phcol is empty.
 *  - ZEO_INTERSECT_EMPTY: the polyhedra are apart from each other, namely, the distance between them
 *    is not less than zTOL times the size of the polyhedra. \a phcol is empty.
 *  - ZEO_INTERSECT_FAILURE: the computation fails, e.g., in allocating memory. \a phcol is empty.
 * \return
 * zIntersectPH3D() returns a pointer \a phcol if the intersection has a volume. If the polyhedra do not
 * intersect, the intersection is degenerate, or the computation fails, the null pointer is returned.
 *
 * zIntersectPH3DStatus() returns the status of the intersection.
 * \sa
 * zCC3DIntersect
 */
__ZEO_EXPORT zPH3D *zIntersectPH3D(zPH3D *ph1, zPH3D *ph2, zPH3D *phcol);
__ZEO_EXPORT zIntersectStatus zIntersectPH3DStatus(zPH3D *ph1, zPH3D *ph2, zPH3D *phcol);

__END_DECLS

#endif /* __ZEO_COL_PH_H__ */
