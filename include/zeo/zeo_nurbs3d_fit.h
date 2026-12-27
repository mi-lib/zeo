/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d_fit - fitting of NURBS curve / surface.
 */

#ifndef __ZEO_NURBS3D_FIT_H__
#define __ZEO_NURBS3D_FIT_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief constraints for zNURBS3DFit() in addition to ZM_NURBS_FIT_FIX_END.
 * They fix the control points on the edges at the start and the end of the first (U) and the second (V)
 * parameters.
 */
#define ZEO_NURBS3D_FIT_FIX_EDGE_US 0x100
#define ZEO_NURBS3D_FIT_FIX_EDGE_UE 0x200
#define ZEO_NURBS3D_FIT_FIX_EDGE_VS 0x400
#define ZEO_NURBS3D_FIT_FIX_EDGE_VE 0x800
#define ZEO_NURBS3D_FIT_FIX_EDGE    ( ZEO_NURBS3D_FIT_FIX_EDGE_US | ZEO_NURBS3D_FIT_FIX_EDGE_UE | ZEO_NURBS3D_FIT_FIX_EDGE_VS | ZEO_NURBS3D_FIT_FIX_EDGE_VE )
/*! \brief constraints for zNURBS3DFit() to close a NURBS smoothly along each axis. */
#define ZEO_NURBS3D_FIT_CLOSE_U     0x1000
#define ZEO_NURBS3D_FIT_CLOSE_V     0x2000
/*! \brief constraints for zNURBS3DFit() to only join the edges at the both ends of each axis. */
#define ZEO_NURBS3D_FIT_JOIN_U      0x4000
#define ZEO_NURBS3D_FIT_JOIN_V      0x8000

/*! \brief parameters on a NURBS curve / surface proportional to the chord length of points on a grid.
 *
 * zNURBS3DChordLengthParam() assigns a pair of parameters (u,v) on a NURBS surface \a nurbs to each of
 * points \a point on a \a num1 x \a num2 grid. The point at (i,j) on the grid is the (i*\a num2+j)-th one
 * of \a point. The result is put into \a param in the same order, which has to be allocated with the same
 * size with \a point.
 * u depends only on i, and v only on j. The first and the last rows and columns of the grid correspond to
 * the edges of the surface, and the intervals of the parameters are proportional to the distances between
 * the adjacent points averaged over the grid. Hence, rows and columns that shrink to a point, e.g., at
 * poles, do not matter. If all the points coincide along an axis, the parameters are assigned at even
 * intervals.
 * For a NURBS curve, give a sequence of points with \a num1 = 1.
 * For a closed curve / surface, the first point, row or column has to be repeated at the last.
 * Only the knots of \a nurbs are referred.
 * \return
 * zNURBS3DChordLengthParam() returns a pointer \a param if it succeeds. If \a nurbs is empty, \a num1 or
 * \a num2 is not positive, or the sizes of \a point and \a param are not \a num1 x \a num2, it returns the
 * null pointer.
 */
__ZEO_EXPORT zVec2DArray *zNURBS3DChordLengthParam(const zNURBS3D *nurbs, const zVec3DArray *point, int num1, int num2, zVec2DArray *param);

/*! \brief fit a NURBS curve / surface to points.
 *
 * zNURBS3DFit() fits a NURBS curve / surface \a nurbs to points \a point, namely, minimizes the sum of
 * the squared distances between the i-th point and the point on \a nurbs at the i-th parameters (u,v) of
 * \a param for all i. The points do not have to be on a grid. \a nurbs has to be allocated in advance,
 * where the numbers of control points and the orders are not changed.
 *
 * The control points are always optimized, and their initial values are not referred except those to be
 * fixed. \a flag is zero or a combination of the following values:
 *  ZM_NURBS_FIT_WEIGHT to optimize the weights,
 *  ZM_NURBS_FIT_PARAM  to optimize the parameters of the points,
 *  ZM_NURBS_FIT_KNOT   to optimize the interior knots along the both axes,
 *  ZM_NURBS_FIT_ALL    to optimize all of them,
 *  ZM_NURBS_FIT_FIX_END to fix the corners of the surface, or the both ends of the curve, on the points
 *  that have the corresponding parameters,
 *  ZEO_NURBS3D_FIT_FIX_EDGE_US, _UE, _VS, _VE and ZEO_NURBS3D_FIT_FIX_EDGE to fix the control points and
 *  the weights on the edge at the start of u, the end of u, the start of v, the end of v, and all the
 *  edges, respectively, at the current values,
 *  ZEO_NURBS3D_FIT_CLOSE_U and _V to close the surface smoothly along the axis of u and v, respectively, and
 *  ZEO_NURBS3D_FIT_JOIN_U and _V to make the edges at the both ends of u and v, respectively, coincide.
 * The control points at the corners on fixed edges are not moved by ZM_NURBS_FIT_FIX_END. For a curve,
 * the edges at the start and the end of v are the both ends of it, and the constraints about u are ignored.
 * The knots have to be multiplexed at the corners and the edges to be fixed as they are initialized by
 * zNURBS3DAlloc().
 *
 * If ZEO_NURBS3D_FIT_CLOSE_U or _V is specified, the knots along the axis are replaced by those at even
 * intervals in the same range, which are not multiplexed at the both ends, and as many control points as
 * the order at the end of the axis coincide with those at the start. It cannot be combined with
 * ZM_NURBS_FIT_KNOT, nor with the constraints to fix the corners or the edges at the both ends of the
 * axis.
 * ZEO_NURBS3D_FIT_JOIN_U and _V do not have those limitations and keep the knots, while a crease might
 * remain at the seam. They require that the knots are multiplexed at the both ends of the axis. If only
 * one of the joined edges is fixed, the other follows it. If both are fixed, that at the start is
 * referred. They are ignored if the surface is smoothly closed along the same axis.
 *
 * \a param is initialized by zNURBS3DChordLengthParam(), for example. It is replaced by the optimized
 * values if ZM_NURBS_FIT_PARAM is specified, where the parameters initially at the ends of the range are
 * fixed. Otherwise, it is not modified. For a curve, only v is referred. If \a param is the null pointer
 * for a curve, the parameters are initialized by zNURBS3DChordLengthParam(), and discarded after fitting.
 *
 * \a tol and \a iter conform to those of zNURBSFit(). If they are zero, the default values are used.
 * \return
 * zNURBS3DFit() returns the number of iterations, which is \a iter if the iteration does not converge, and
 * zero if only the control points are optimized. If it fails, it returns -1, where \a nurbs and \a param
 * are not modified. It fails if \a nurbs or \a point is empty, the sizes of \a point and \a param
 * mismatch, \a param is the null pointer for a surface, a parameter is out of range, the specified
 * constraints are unavailable, or it fails to allocate memory.
 * \notes
 * Ridges can be formed only along the parameter axes.
 * The knots are not fixed by ZEO_NURBS3D_FIT_FIX_EDGE. The shapes of the fixed edges are changed if
 * ZM_NURBS_FIT_KNOT is also specified.
 * If points are noisy, a crease joined by ZEO_NURBS3D_FIT_JOIN_U or _V might be sharp, particularly when
 * ZM_NURBS_FIT_PARAM is specified.
 * \sa
 * zNURBSFit, zNURBS3DChordLengthParam
 */
__ZEO_EXPORT int zNURBS3DFit(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVec2DArray *zNURBS3D::chordLengthParam(const zVec3DArray *point, int num1, int num2, zVec2DArray *param) const { return zNURBS3DChordLengthParam( this, point, num1, num2, param ); }
inline zVec2DArray *zNURBS3D::chordLengthParam(const zVec3DArray &point, int num1, int num2, zVec2DArray &param) const { return zNURBS3DChordLengthParam( this, &point, num1, num2, &param ); }
inline int zNURBS3D::fit(const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter){ return zNURBS3DFit( this, point, param, flag, tol, iter ); }
inline int zNURBS3D::fit(const zVec3DArray &point, zVec2DArray &param, int flag, double tol, int iter){ return zNURBS3DFit( this, &point, &param, flag, tol, iter ); }
#endif /* __cplusplus */

#endif /* __ZEO_NURBS3D_FIT_H__ */
