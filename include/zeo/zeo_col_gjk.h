/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_gjk - collision checking: Gilbert-Johnson-Keerthi's algorithm.
 */

#ifndef __ZEO_COL_GJK_H__
#define __ZEO_COL_GJK_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief Gilbert-Johnson-Keerthi algorithm for collision detection.
 *
 * zGJK() finds a pair of the closest points of convex hulls of two sets of 3D points \a data1 and
 * \a data2 based on a method proposed by Gilbert et al.:
 *   E. G. Gilbert, D. W. Johnson, and S. S. Keerthi, A Fast Procedure for Computing the Distance
 *   Between Complex Objects in Three-Dimensional Space, IEEE Journal of Robotics and Automation,
 *   4(2):193-203, 1988.
 * The pair of the closest points is stored in \a c1 and \a c2. The distance between them is computed
 * within the tolerance, which is slightly larger than the rounding error and is proportional to the
 * size of the problem, namely, the maximum norm of the points and of their differences concerned in the
 * computation. It is about 1.8e-15 times the size.
 * \return
 * zGJK() returns the true value if the convex hulls intersect, namely, the distance between them is not
 * larger than the tolerance. In this case, a point in the intersection is put into \a c1 and \a c2,
 * which coincide with each other within the tolerance.
 * Otherwise, it returns the false value.
 *
 * zGJKPoint() finds the closest point of the convex hull of a set of 3D points \a data to a 3D point
 * \a p in the same way with zGJK(). The closest point is stored in \a c. The distance between \a p and
 * \a c is computed within the same tolerance with zGJK().
 * \return
 * zGJKPoint() returns the true value if \a p is inside of the convex hull, namely, the distance
 * between them is not larger than the tolerance. In this case, a point that coincides with \a p
 * within the tolerance is put into \a c. Otherwise, it returns the false value.
 */
__ZEO_EXPORT bool zGJK(zVec3DData *data1, zVec3DData *data2, zVec3D *c1, zVec3D *c2);
__ZEO_EXPORT bool zGJKPoint(zVec3DData *data, zVec3D *p, zVec3D *c);

/*! \brief signed penetration depth of two convex hulls.
 *
 * zGJKDepth() finds the penetration depth of the convex hulls of two sets of 3D points \a data1 and
 * \a data2 based on the expanding polytope algorithm proposed by van den Bergen:
 *   G. van den Bergen, Proximity Queries and Penetration Depth Computation on 3D Game Objects, Game
 *   Developers Conference, 2001.
 * If the convex hulls intersect, a pair of points on them, the difference of which is the shortest
 * translation to separate them, is stored in \a c1 and \a c2. Otherwise, the pair of the closest
 * points is stored in \a c1 and \a c2 as zGJK().
 * \return
 * zGJKDepth() returns the penetration depth if the convex hulls intersect, where zero is returned if
 * it is not larger than the tolerance of zGJK(). If they are apart from each other, it returns the
 * negative of the distance between them. If it fails to compute the penetration depth, it returns
 * -HUGE_VAL.
 */
__ZEO_EXPORT double zGJKDepth(zVec3DData *data1, zVec3DData *data2, zVec3D *c1, zVec3D *c2);

/*! \brief check if two convex hulls penetrate each other deeper than a tolerance.
 *
 * zGJKIsPenetrated() checks if the penetration depth of the convex hulls of two sets of 3D points
 * \a data1 and \a data2 is larger than \a depth_tol, which has to be non-negative.
 * It is equivalent to comparing the value returned by zGJKDepth() with \a depth_tol, but is faster since
 * the depth itself is not computed.
 * \return
 * zGJKIsPenetrated() returns the true value if the penetration depth is larger than \a depth_tol.
 * Otherwise, including the case that the convex hulls are apart from or touch each other within the
 * tolerance of zGJK(), it returns the false value.
 */
__ZEO_EXPORT bool zGJKIsPenetrated(zVec3DData *data1, zVec3DData *data2, double depth_tol);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zeo { namespace col {
inline bool gjk(zVec3DData *data1, zVec3DData *data2, zVec3D *c1, zVec3D *c2){ return zGJK( data1, data2, c1, c2 ); }
inline bool gjkPoint(zVec3DData *data, zVec3D *p, zVec3D *c){ return zGJKPoint( data, p, c ); }
inline double gjkDepth(zVec3DData *data1, zVec3DData *data2, zVec3D *c1, zVec3D *c2){ return zGJKDepth( data1, data2, c1, c2 ); }
inline bool gjkIsPenetrated(zVec3DData *data1, zVec3DData *data2, double depth_tol){ return zGJKIsPenetrated( data1, data2, depth_tol ); }
} } /* namespace zeo::col */
#endif /* __cplusplus */

#endif /* __ZEO_COL_GJK_H__ */
