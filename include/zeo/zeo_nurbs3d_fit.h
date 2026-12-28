/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d_fit - fitting of NURBS curve / surface.
 */

#ifndef __ZEO_NURBS3D_FIT_H__
#define __ZEO_NURBS3D_FIT_H__

#include <zeo/zeo_bv3d.h>

/*! \struct zNURBS3DFitter
 * \brief settings to fit a NURBS curve / surface to points.
 *
 * zNURBS3DFitter is for those who want to adjust how to fit a NURBS in detail. zNURBS3DFit() and
 * zNURBS3DFitClosed() / zNURBS3DFitOpen() are easier to use.
 *
 * reg_coeff is a regularization coefficient, which conforms to that of zNURBSFitter. It prevents control
 * points with few points around from going far away. The larger it is, the smoother but the less accurate the
 * result is. If it is negative, a value suitable for each function is automatically chosen.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zNURBS3DFitter ){
  int flag;         /*!< \brief combination of flags to specify variables to be optimized and constraints */
  double reg_coeff; /*!< \brief regularization coefficient (automatically chosen if negative) */
  double tol;       /*!< \brief tolerance for termination (the default value if zero) */
  int iter;         /*!< \brief maximum number of iterations (the default value if zero) */
#ifdef __cplusplus
  zNURBS3DFitter();
  zNURBS3DFitter *init();
  int solve(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param) const;
  int solve(zNURBS3D &nurbs, const zVec3DArray &point, zVec2DArray &param) const;
  int solveClosed(zNURBS3D *nurbs, const zVec3DArray *point) const;
  int solveClosed(zNURBS3D &nurbs, const zVec3DArray &point) const;
  int solveOpen(zNURBS3D *nurbs, const zVec3DArray *point) const;
  int solveOpen(zNURBS3D &nurbs, const zVec3DArray &point) const;
#endif /* __cplusplus */
};

/*! \brief set parameters of a fitter of a NURBS curve / surface. */
#define zNURBS3DFitterSetFlag(fitter,f)     ( (fitter)->flag = (f) )
#define zNURBS3DFitterSetRegCoeff(fitter,c) ( (fitter)->reg_coeff = (c) )
#define zNURBS3DFitterSetTol(fitter,t)      ( (fitter)->tol = (t) )
#define zNURBS3DFitterSetIter(fitter,n)     ( (fitter)->iter = (n) )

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
/*! \brief constraints for zNURBS3DFit() to shrink edges to a point, e.g. poles of a sphere. */
#define ZEO_NURBS3D_FIT_POLE_US     0x10000
#define ZEO_NURBS3D_FIT_POLE_UE     0x20000
#define ZEO_NURBS3D_FIT_POLE_VS     0x40000
#define ZEO_NURBS3D_FIT_POLE_VE     0x80000
#define ZEO_NURBS3D_FIT_POLE_U      ( ZEO_NURBS3D_FIT_POLE_US | ZEO_NURBS3D_FIT_POLE_UE )
#define ZEO_NURBS3D_FIT_POLE_V      ( ZEO_NURBS3D_FIT_POLE_VS | ZEO_NURBS3D_FIT_POLE_VE )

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
 *  ZEO_NURBS3D_FIT_CLOSE_U and _V to close the surface smoothly along the axis of u and v, respectively,
 *  ZEO_NURBS3D_FIT_JOIN_U and _V to make the edges at the both ends of u and v, respectively, coincide, and
 *  ZEO_NURBS3D_FIT_POLE_US, _UE, _VS and _VE to shrink the edge at the start of u, the end of u, the start of
 *  v and the end of v, respectively, to a point. ZEO_NURBS3D_FIT_POLE_U and _V are for the both ends of u
 *  and v, respectively.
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
 * ZEO_NURBS3D_FIT_POLE_US, _UE, _VS and _VE require that the knots are multiplexed at the edge, so that they
 * cannot be combined with ZEO_NURBS3D_FIT_CLOSE_U or _V along the same axis. The surface is not necessarily
 * smooth at the pole. If an edge to be shrunk is also fixed, the first control point on it is referred.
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
 * zNURBSFit, zNURBS3DChordLengthParam, zNURBS3DFitClosed, zNURBS3DFitOpen, zNURBS3DFitterSolve
 */
__ZEO_EXPORT int zNURBS3DFit(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter);

/*! \brief initialize a fitter of a NURBS curve / surface with the default settings. */
__ZEO_EXPORT zNURBS3DFitter *zNURBS3DFitterInit(zNURBS3DFitter *fitter);

/*! \brief fit a NURBS curve / surface to points by a fitter.
 *
 * zNURBS3DFitterSolve() fits a NURBS curve / surface \a nurbs to points \a point based on settings of
 * \a fitter, which has to be initialized by zNURBS3DFitterInit() in advance. \a param and the settings
 * conform to those of zNURBS3DFit(). If the regularization coefficient of \a fitter is not set, the
 * regularization is not applied.
 * \return
 * zNURBS3DFitterSolve() returns the same value with zNURBS3DFit().
 * \sa
 * zNURBS3DFit, zNURBS3DFitterSolveClosed, zNURBS3DFitterSolveOpen
 */
__ZEO_EXPORT int zNURBS3DFitterSolve(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param);

/*! \brief default regularization coefficient to fit a NURBS surface to scattered points. */
#define ZEO_NURBS3D_FIT_REG_COEFF_DEFAULT ( 1.0e-3 )

/*! \brief fit a NURBS surface to scattered points.
 *
 * zNURBS3DFitClosed() and zNURBS3DFitOpen() fit a NURBS surface \a nurbs to scattered points \a point, which
 * can be in any order. \a nurbs has to be allocated by zNURBS3DAlloc() in advance, where the numbers of
 * control points and the orders are not changed.
 * zNURBS3DFitClosed() is for a closed surface without holes like a ball.
 * zNURBS3DFitOpen() is for an open surface with only one outline and without holes like a sheet or a bowl.
 *
 * \a flag is zero for a smooth surface, or a combination of the following values:
 *  ZM_NURBS_FIT_KNOT   to optimize the knots, which is suitable for a surface with ridges, and
 *  ZM_NURBS_FIT_WEIGHT to optimize the weights.
 * The other flags are ignored. \a tol and \a iter conform to those of zNURBS3DFit().
 *
 * zNURBS3DFitterSolveClosed() and zNURBS3DFitterSolveOpen() do the same based on settings of \a fitter, which
 * has to be initialized by zNURBS3DFitterInit() in advance. If the regularization coefficient of \a fitter is
 * not set, ZEO_NURBS3D_FIT_REG_COEFF_DEFAULT is used.
 * \return
 * These functions return the number of iterations, which is the maximum number of iterations if the iteration
 * does not converge. If they fail, they return -1, where \a nurbs is not modified. They fail if \a nurbs or
 * \a point is empty, \a nurbs is a curve, or they fail to allocate memory. zNURBS3DFitClosed() and
 * zNURBS3DFitterSolveClosed() also fail if all points are on a plane, or the knots of \a nurbs are not
 * multiplexed at the both ends. zNURBS3DFitOpen() and zNURBS3DFitterSolveOpen() also fail if all points are on
 * a line.
 * \notes
 * zNURBS3DFitClosed() is not reliable if some points overlap when they are seen from around the center of the
 * shape, e.g. those on a largely bent tube. If it is applied to points on an open surface, the openings are
 * covered by surfaces that might largely stick out.
 * zNURBS3DFitOpen() is not reliable if some points overlap both when they are seen from one direction and when
 * they are seen from around the center of the shape. It is not available for a tube with openings at the both
 * ends. Dents of the outline are filled. The direction of the normal vector of the result is not determined.
 * \sa
 * zNURBS3DFit
 */
__ZEO_EXPORT int zNURBS3DFitClosed(zNURBS3D *nurbs, const zVec3DArray *point, int flag, double tol, int iter);
__ZEO_EXPORT int zNURBS3DFitOpen(zNURBS3D *nurbs, const zVec3DArray *point, int flag, double tol, int iter);
__ZEO_EXPORT int zNURBS3DFitterSolveClosed(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point);
__ZEO_EXPORT int zNURBS3DFitterSolveOpen(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVec2DArray *zNURBS3D::chordLengthParam(const zVec3DArray *point, int num1, int num2, zVec2DArray *param) const { return zNURBS3DChordLengthParam( this, point, num1, num2, param ); }
inline zVec2DArray *zNURBS3D::chordLengthParam(const zVec3DArray &point, int num1, int num2, zVec2DArray &param) const { return zNURBS3DChordLengthParam( this, &point, num1, num2, &param ); }
inline int zNURBS3D::fit(const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter){ return zNURBS3DFit( this, point, param, flag, tol, iter ); }
inline int zNURBS3D::fit(const zVec3DArray &point, zVec2DArray &param, int flag, double tol, int iter){ return zNURBS3DFit( this, &point, &param, flag, tol, iter ); }
inline zNURBS3DFitter::zNURBS3DFitter(){ zNURBS3DFitterInit( this ); }
inline zNURBS3DFitter *zNURBS3DFitter::init(){ return zNURBS3DFitterInit( this ); }
inline int zNURBS3DFitter::solve(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param) const { return zNURBS3DFitterSolve( this, nurbs, point, param ); }
inline int zNURBS3DFitter::solve(zNURBS3D &nurbs, const zVec3DArray &point, zVec2DArray &param) const { return zNURBS3DFitterSolve( this, &nurbs, &point, &param ); }
inline int zNURBS3D::fitClosed(const zVec3DArray *point, int flag, double tol, int iter){ return zNURBS3DFitClosed( this, point, flag, tol, iter ); }
inline int zNURBS3D::fitClosed(const zVec3DArray &point, int flag, double tol, int iter){ return zNURBS3DFitClosed( this, &point, flag, tol, iter ); }
inline int zNURBS3DFitter::solveClosed(zNURBS3D *nurbs, const zVec3DArray *point) const { return zNURBS3DFitterSolveClosed( this, nurbs, point ); }
inline int zNURBS3DFitter::solveClosed(zNURBS3D &nurbs, const zVec3DArray &point) const { return zNURBS3DFitterSolveClosed( this, &nurbs, &point ); }
inline int zNURBS3D::fitOpen(const zVec3DArray *point, int flag, double tol, int iter){ return zNURBS3DFitOpen( this, point, flag, tol, iter ); }
inline int zNURBS3D::fitOpen(const zVec3DArray &point, int flag, double tol, int iter){ return zNURBS3DFitOpen( this, &point, flag, tol, iter ); }
inline int zNURBS3DFitter::solveOpen(zNURBS3D *nurbs, const zVec3DArray *point) const { return zNURBS3DFitterSolveOpen( this, nurbs, point ); }
inline int zNURBS3DFitter::solveOpen(zNURBS3D &nurbs, const zVec3DArray &point) const { return zNURBS3DFitterSolveOpen( this, &nurbs, &point ); }
#endif /* __cplusplus */

#endif /* __ZEO_NURBS3D_FIT_H__ */
