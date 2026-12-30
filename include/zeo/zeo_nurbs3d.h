/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d - NURBS curve / surface.
 */
#ifndef __ZEO_NURBS3D_H__
#define __ZEO_NURBS3D_H__

#include <zeo/zeo_vec2d.h>
#include <zeo/zeo_ph3d.h>

/*! \struct zNURBS3DCPCell
 * \brief cell of 3D NURBS containing a control point and weight.
 *
 * zNURBS3DCPCell is a cell of 3D NURBS that contains a control
 * point and associated weight.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zNURBS3DCPCell ){
  zVec3D cp; /*!< control point */
  double w;  /*!< weight */
};

/*! \struct zNURBS3DCPNet
 * \brief a net of control points for 3D NURBS.
 *
 * zNURBS3DCPNet is a net of control points for 3D NURBS.
 * It is defined with a macro zArray2Class.
 * \sa zArray2Class.
 */
ZEDA_DEF_ARRAY2_CLASS( zNURBS3DCPNet, zNURBS3DCPCell );

/*! \struct zNURBS3D
 * \brief 3D NURBS curve and surface.
 *
 * zNURBS3D is a 3D NURBS that represents curve and surface.
 *
 * In C++, a NURBS can be moved, but cannot be copied. Use clone() to duplicate it. alloc(),
 * createRevolution(), createTorus() and fromZTK() destroy the previous contents if they succeed, and
 * keep them otherwise. clone() and mirror() do the same with the contents of the given destination.
 * toPH() destroys the previous contents of the given polyhedron.
 * The methods that take an index of the axis, two indices or two parameters are for surfaces, and
 * those of the same names without them are for curves, which correspond to zNURBS3D1*.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zNURBS3D ){
  zBSplineParam param[2]; /*!< \brief B-spline parameter */
  zNURBS3DCPNet cpnet;    /*!< \brief a net of control points */
#ifdef __cplusplus
  zNURBS3D();
  zNURBS3D(const zNURBS3D &) = delete;
  zNURBS3D(zNURBS3D &&src) noexcept;
  zNURBS3D &operator=(const zNURBS3D &) = delete;
  zNURBS3D &operator=(zNURBS3D &&src) noexcept;
  ~zNURBS3D();
  zNURBS3D *init();
  zNURBS3D *alloc(int size1, int size2, int order1, int order2);
  zNURBS3D *alloc(int size, int _order);
  void destroy();
  zNURBS3D *clone(zNURBS3D *dest) const;
  zNURBS3D *clone(zNURBS3D &dest) const;
  zNURBS3D *mirror(zNURBS3D *dest, zAxis axis = zY) const;
  zNURBS3D *mirror(zNURBS3D &dest, zAxis axis = zY) const;
  zNURBS3D *xform(const zFrame3D *frame, zNURBS3D *dest) const;
  zNURBS3D *xform(const zFrame3D &frame, zNURBS3D &dest) const;
  zNURBS3D *xformInv(const zFrame3D *frame, zNURBS3D *dest) const;
  zNURBS3D *xformInv(const zFrame3D &frame, zNURBS3D &dest) const;
  int order(int i) const;
  int order() const;
  int knotNum(int i) const;
  int knotNum() const;
  double knot(int i, int j) const;
  double knot(int j) const;
  void setKnot(int i, int j, double val);
  void setKnot(int j, double val);
  double knotS(int i) const;
  double knotS() const;
  double knotE(int i) const;
  double knotE() const;
  double knotSlice(int i, int k) const;
  double knotSlice(int k) const;
  void knotNormalize(int i);
  void knotNormalize();
  void knotScale(int i, double knot_s, double knot_e);
  void knotScale(double knot_s, double knot_e);
  int insertKnot(int axis, double t);
  int insertKnot(double t);
  bool deleteKnot(int axis, int i, double tol);
  bool deleteKnot(int i, double tol);
  int slice(int i) const;
  int slice() const;
  void setSlice(int nu, int nv);
  void setSlice(int n);
  int cpNum(int i) const;
  int cpNum() const;
  double weight(int i, int j) const;
  double weight(int j) const;
  void setWeight(int i, int j, double val);
  void setWeight(int j, double val);
  zVec3D *cp(int i, int j);
  zVec3D *cp(int j);
  const zVec3D *cp(int i, int j) const;
  const zVec3D *cp(int j) const;
  void setCP(int i, int j, const zVec3D *val);
  void setCP(int j, const zVec3D *val);
  void setCP(int i, int j, const zVec3D &val);
  void setCP(int j, const zVec3D &val);
  zVec3D *vec(double u, double v, zVec3D *p) const;
  zVec3D *vec(double t, zVec3D *p) const;
  zVec3D *vecTSpace(double u, double v, zVec3D *p, zVec3D *n, zVec3D *t1, zVec3D *t2) const;
  zVec3D *vecTan(double u, double v, zVec3D *p, zVec3D *t1, zVec3D *t2) const;
  zVec3D *vecTan(double t, zVec3D *p, zVec3D *tangent) const;
  zVec3D *vecNorm(double u, double v, zVec3D *p, zVec3D *n) const;
  double closest(const zVec3D *point, zVec3D *closestpoint, double *u = NULL, double *v = NULL) const;
  double closest(const zVec3D &point, zVec3D *closestpoint, double *u = NULL, double *v = NULL) const;
  double signedClosest(const zVec3D *point, zVec3D *closestpoint, double *u = NULL, double *v = NULL) const;
  double signedClosest(const zVec3D &point, zVec3D *closestpoint, double *u = NULL, double *v = NULL) const;
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  double signedDistanceFromPoint(const zVec3D *point) const;
  double signedDistanceFromPoint(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec3D &point, double margin = zTOL) const;
  zNURBS3D *createRevolution(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, const double r[], const double z[], const double w[], int n, int _order, const double knot[] = NULL);
  zNURBS3D *createRevolution(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, const double r[], const double z[], const double w[], int n, int _order, const double knot[] = NULL);
  zNURBS3D *createTorus(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rring, double rsection);
  zNURBS3D *createTorus(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double rring, double rsection);
  zVec2DArray *chordLengthParam(const zVec3DArray *point, int num1, int num2, zVec2DArray *param) const;
  zVec2DArray *chordLengthParam(const zVec3DArray &point, int num1, int num2, zVec2DArray &param) const;
  int fit(const zVec3DArray *point, zVec2DArray *param, int flag = 0, double tol = 0, int iter = 0);
  int fit(const zVec3DArray &point, zVec2DArray &param, int flag = 0, double tol = 0, int iter = 0);
  int fitClosed(const zVec3DArray *point, int flag = 0, double tol = 0, int iter = 0);
  int fitClosed(const zVec3DArray &point, int flag = 0, double tol = 0, int iter = 0);
  int fitOpen(const zVec3DArray *point, int flag = 0, double tol = 0, int iter = 0);
  int fitOpen(const zVec3DArray &point, int flag = 0, double tol = 0, int iter = 0);
  zPH3D *toPH(zPH3D *ph) const;
  zNURBS3D *fromZTK(ZTK *ztk);
  void fprintZTK(FILE *fp = stdout) const;
 private:
  zNURBS3D *moveto(zNURBS3D &dest) noexcept; /* replace the contents of another NURBS */
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zNURBS3DOrder(nurbs,i)       (nurbs)->param[(i)].order
#define zNURBS3DKnotNum(nurbs,i)     zBSplineParamKnotNum( &(nurbs)->param[(i)] )
#define zNURBS3DKnot(nurbs,i,j)      zBSplineParamKnot( &(nurbs)->param[(i)], j )
#define zNURBS3DSetKnot(nurbs,i,j,v) zBSplineParamSetKnot( &(nurbs)->param[(i)], j, v )
#define zNURBS3DKnotS(nurbs,i)       zBSplineParamKnotS( &(nurbs)->param[(i)] )
#define zNURBS3DKnotE(nurbs,i)       zBSplineParamKnotE( &(nurbs)->param[(i)] )
#define zNURBS3DKnotSlice(nurbs,i,k) zBSplineParamKnotSlice( &(nurbs)->param[(i)], k )
#define zNURBS3DSlice(nurbs,i)       (nurbs)->param[(i)].slice

/*! \brief set numbers of slices of a NURBS curve / surface. */
#define zNURBS3DSetSlice(nurbs,nu,nv) do{\
  zBSplineParamSetSlice( &(nurbs)->param[0], nu );\
  zBSplineParamSetSlice( &(nurbs)->param[1], nv );\
} while(0)

#define zNURBS3DCPNum(nurbs,i)         zArray2Size(&(nurbs)->cpnet,i)
#define zNURBS3DWeight(nurbs,i,j)      ( zArray2ElemNC(&(nurbs)->cpnet,i,j)->w )
#define zNURBS3DSetWeight(nurbs,i,j,v) ( zNURBS3DWeight(nurbs,i,j) = (v) )
#define zNURBS3DCP(nurbs,i,j)          ( &zArray2ElemNC(&(nurbs)->cpnet,i,j)->cp )
#define zNURBS3DSetCP(nurbs,i,j,v)     zVec3DCopy( v, zNURBS3DCP(nurbs,i,j) )

#define zNURBS3D1KnotNum(nurbs)        zNURBS3DKnotNum(nurbs,1)
#define zNURBS3D1Knot(nurbs,j)         zNURBS3DKnot(nurbs,1,j)
#define zNURBS3D1SetKnot(nurbs,j,v)    zNURBS3DSetKnot(nurbs,1,j,v)
#define zNURBS3D1KnotS(nurbs)          zNURBS3DKnotS(nurbs,1)
#define zNURBS3D1KnotE(nurbs)          zNURBS3DKnotE(nurbs,1)
#define zNURBS3D1KnotSlice(nurbs,k)    zNURBS3DKnotSlice(nurbs,1,k)
#define zNURBS3D1Slice(nurbs)          zNURBS3DSlice(nurbs,1)
#define zNURBS3D1SetSlice(nurbs,k)     zNURBS3DSetSlice(nurbs,0,k)

#define zNURBS3D1CPNum(nurbs)          zNURBS3DCPNum(nurbs,1)
#define zNURBS3D1Weight(nurbs,j)       zNURBS3DWeight(nurbs,0,j)
#define zNURBS3D1SetWeight(nurbs,j,v)  zNURBS3DSetWeight(nurbs,0,j,v)
#define zNURBS3D1CP(nurbs,j)           zNURBS3DCP(nurbs,0,j)
#define zNURBS3D1SetCP(nurbs,j,v)      zNURBS3DSetCP(nurbs,0,j,v)

/*! \brief allocate a NURBS curve / surface.
 *
 * zNURBS3D1Alloc() allocates a NURBS curve \a nurbs from a given
 * number of control points and the order in the axis. The control
 * points and associated weights can be assigned afterward.
 * \a order is the order of parameter for the curve, which has to
 * satisfy 0 <= \a order < \a size.
 * Knots are initialized as a uniform Bezier spline curve with fixed
 * boundary points. The knot vector can be modified later.
 *
 * zNURBS3DAlloc() allocates a NURBS surface \a nurbs from given
 * two numbers for a net of control points and two orders in each
 * axis. The control points and associated weights can be assigned
 * afterward.
 * \a order1 and \a order2 are the orders of each parameter for the
 * surface, which have to satisfy \a order1 < \a size1 and \a order2 < \a size2.
 * Knots are initialized as a uniform Bezier spline surface with
 * fixed boundary points. The knot vectors can be modified later.
 * \return
 * zNURBS3D1Alloc() and zNURBS3D2Alloc() return the true value if
 * they succeed to allocate memory of the NURBS3D curve / surface.
 * If the order is larger than or equal to the number of control
 * points in corresponding axis plus one or they fail to allocate
 * memory, the false value is returned.
 */
__ZEO_EXPORT bool zNURBS3DAlloc(zNURBS3D *nurbs, int size1, int size2, int order1, int order2);
#define zNURBS3D1Alloc(nurbs,size,order) zNURBS3DAlloc( nurbs, 1, size, 0, order )

/*! \brief initialize a NURBS curve / surface.
 *
 * zNURBS3DInit() initializes a NURBS curve / surface \a nurbs
 * by reseting properties.
 */
__ZEO_EXPORT zNURBS3D *zNURBS3DInit(zNURBS3D *nurbs);

/*! \brief destroy a NURBS curve / surface.
 *
 * zNURBS3DDestroy() destroys a NURBS curve / surface \a nurbs.
 */
__ZEO_EXPORT void zNURBS3DDestroy(zNURBS3D *nurbs);

/*! \brief copy, clone and mirror a NURBS curve / surface.
 *
 * zNURBS3DCopy() copies a NURBS curve / surface \a src to \a dest, which has to be allocated with the
 * same size and orders with those of \a src.
 *
 * zNURBS3DClone() clones \a src to \a dest. zNURBS3DMirror() mirrors \a src about an axis \a axis and
 * puts it into \a dest. They allocate \a dest inside.
 * \return
 * zNURBS3DCopy(), zNURBS3DClone() and zNURBS3DMirror() return a pointer \a dest if they succeed.
 * Otherwise, they return the null pointer.
 * \notes
 * The direction of the first parameter of the surface is reversed by zNURBS3DMirror(), so that the
 * normal vectors are also mirrored. Namely, the point at (u,v) on \a dest is the mirror of that at
 * (us+ue-u,v) on \a src, where us and ue are the both ends of the first parameter.
 */
__ZEO_EXPORT zNURBS3D *zNURBS3DCopy(const zNURBS3D *src, zNURBS3D *dest);
__ZEO_EXPORT zNURBS3D *zNURBS3DClone(const zNURBS3D *src, zNURBS3D *dest);
__ZEO_EXPORT zNURBS3D *zNURBS3DMirror(const zNURBS3D *src, zNURBS3D *dest, zAxis axis);

/*! \brief transform control points of a NURBS curve / surface. */
__ZEO_EXPORT zNURBS3D *zNURBS3DXform(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest);
/*! \brief inversely transform control points of a NURBS curve / surface. */
__ZEO_EXPORT zNURBS3D *zNURBS3DXformInv(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest);

/*! \brief normalize the knot vectors of a NURBS surface.
 *
 * zNURBS3DKnotNormalize() normalizes knot vectors in \a i axis of a NURBS surface \a nurbs
 * so that it starts from 0 and ends to 1.
 */
#define zNURBS3DKnotNormalize(nurbs,i) zBSplineParamKnotNormalize( &(nurbs)->param[(i)] )

/*! \brief normalize the knot vectors of a NURBS curve.
 *
 * zNURBS3D1KnotNormalize() normalizes knot vectors of a NURBS curve \a nurbs so that it starts
 * from 0 and ends to 1.
 */
#define zNURBS3D1KnotNormalize(nurbs)  zNURBS3DKnotNormalize(nurbs,1)

/*! \brief scale the knot vectors of a NURBS surface.
 *
 * zNURBS3DKnotScale() scales knot vectors in \a i axis of a NURBS surface \a nurbs so that
 * it starts from \a knot_s and ends to \a knot_e.
 */
#define zNURBS3DKnotScale(nurbs,i,knot_s,knot_e) zBSplineParamKnotScale( &(nurbs)->param[(i)], knot_s, knot_e )

/*! \brief scale the knot vectors of a NURBS curve.
 *
 * zNURBS3DKnotScale() scales knot vectors of a NURBS curve \a nurbs so that it starts from
 * \a knot_s and ends to \a knot_e.
 */
#define zNURBS3D1KnotScale(nurbs,knot_s,knot_e)  zNURBS3DKnotScale( nurbs, 1, knot_s, knot_e )

/*! \brief insert and delete a knot of a NURBS curve / surface.
 *
 * zNURBS3DInsertKnot() inserts a knot \a t in \a axis (0 or 1) of a NURBS surface \a nurbs without changing
 * the shape. The number of control points in the axis is increased by one. \a t has to be within the range of
 * the axis, and the multiplicity of the knot must not exceed the order after the insertion.
 *
 * zNURBS3DDeleteKnot() deletes the \a i th knot in \a axis from \a nurbs. The number of control points in the
 * axis is decreased by one. Only the knots inside of the ends of the range can be deleted, namely, \a i has
 * to be more than the order and less than the number of control points in the axis.
 * The deletion changes the shape in general. The knot is deleted only if the distance between the points on
 * the original and the resultant surfaces at any parameters is guaranteed not to exceed \a tol, and all the
 * weights around it are positive. A small positive value for \a tol deletes only redundant knots.
 *
 * zNURBS3D1InsertKnot() and zNURBS3D1DeleteKnot() are for curves.
 * \return
 * zNURBS3DInsertKnot() and zNURBS3D1InsertKnot() return the index of the inserted knot, or -1 if they fail.
 * zNURBS3DDeleteKnot() and zNURBS3D1DeleteKnot() return the true value if they delete the knot. Otherwise,
 * they return the false value.
 * If they fail, \a nurbs is not changed.
 * \notes
 * The deviations are accumulated when knots are deleted repeatedly.
 */
__ZEO_EXPORT int zNURBS3DInsertKnot(zNURBS3D *nurbs, int axis, double t);
__ZEO_EXPORT bool zNURBS3DDeleteKnot(zNURBS3D *nurbs, int axis, int i, double tol);
#define zNURBS3D1InsertKnot(nurbs,t)     zNURBS3DInsertKnot( nurbs, 1, t )
#define zNURBS3D1DeleteKnot(nurbs,i,tol) zNURBS3DDeleteKnot( nurbs, 1, i, tol )

/*! \brief compute a vector on NURBS curve / surface.
 *
 * zNURBS3D1Vec() computes a 3D vector on a NURBS curve \a nurbs
 * with respect to a given parameter \a t. The result is put into
 * \a p.
 *
 * zNURBS3DVec() computes a 3D vector on a NURBS curve / surface
 * \a nurbs with respect to given parameters \a u and \a v. The
 * result is put into \a p.
 * \return
 * zNURBS3D1Vec() returns a pointer \a v if \a t is valid.
 * zNURBS3DVec() returns a pointer \a v if \a u and \a v are valid.
 * Otherwise, the null vector is returned.
 */
__ZEO_EXPORT zVec3D *zNURBS3DVec(const zNURBS3D *nurbs, double u, double v, zVec3D *p);
#define zNURBS3D1Vec(nurbs,t,p) zNURBS3DVec( nurbs, 0, t, p )

/*! \brief compute a position and normal vectors on NURBS surface.
 *
 * zNURBS3DVecNorm() computes a 3D position vector on a NURBS surface
 * \a nurbs together with its normal and tangential vectors at a given
 * parameter \a u and \a v. The position vector and the normal vector
 * are put into \a p and \a n, respectively. The two tangential vectors
 * are put into \a t1 and \a t2, unless the null pointers are given
 * for them.
 * \return
 * zNURBS3DVecNorm() returns a pointer \a p.
 */
__ZEO_EXPORT zVec3D *zNURBS3DVecTSpace(const zNURBS3D *nurbs, double u, double v, zVec3D *p, zVec3D *n, zVec3D *t1, zVec3D *t2);

#define zNURBS3DVecTan(nurbs,u,v,p,t1,t2) zNURBS3DVecTSpace( nurbs, u, v, p, NULL, t1, t2 )
#define zNURBS3DVecNorm(nurbs,u,v,p,n)    zNURBS3DVecTSpace( nurbs, u, v, p, n, NULL, NULL )
#define zNURBS3D1VecTan(nurbs,u,v,p,t)    zNURBS3DVecTan( nurbs, u, v, p, NULL, t )

/*! \brief closest point of a 3D point on a NURBS surface.
 *
 * zNURBS3DClosest() finds the closest point on a NURBS surface
 * \a nurbs from a point \a p. The result is put into \a cp.
 * If \a u and \a v are non-null, the corresponding parameters are
 * stored.
 *
 * zNURBS3DSignedClosest() is identical with zNURBS3DClosest(), since a NURBS surface is not necessarily
 * closed. Note that the distance it returns is not signed.
 * \return
 * zNURBS3DClosest() returns the distance between \a p and \a cp. If \a nurbs is empty, it returns
 * HUGE_VAL and does not update \a cp. If it fails to allocate memory, it also returns HUGE_VAL.
 * \notes
 * If the distance has multiple local minima close to each other in a patch between knots, or \a nurbs has
 * negative weights, the closest one might be missed on rare occasions.
 */
__ZEO_EXPORT double zNURBS3DClosest(const zNURBS3D *nurbs, const zVec3D *p, zVec3D *cp, double *u, double *v);
#define zNURBS3DSignedClosest(nurbs,p,cp,u,v) zNURBS3DClosest( nurbs, p, cp, u, v )

/*! \brief distance from a point to a NURBS surface.
 *
 * zNURBS3DDistFromPoint() calculates the distance from a 3D point \a p to a NURBS surface \a nurbs,
 * which is the distance between \a p and the closest point on \a nurbs found by zNURBS3DClosest().
 * \return
 * zNURBS3DDistFromPoint() returns the distance from \a p to \a nurbs.
 */
__ZEO_EXPORT double zNURBS3DDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p);

/*! \brief signed distance from a point to a NURBS surface and inside check.
 *
 * zNURBS3DSignedDistFromPoint() calculates the signed distance from a 3D point \a p to a NURBS
 * surface \a nurbs. It is positive if \a p is on the side to which the normal vector at the closest
 * point on \a nurbs is directed, and negative otherwise.
 *
 * zNURBS3DPointIsInside() checks if \a p is inside of \a nurbs, namely, if the signed distance from
 * \a p to \a nurbs is less than a margin \a margin.
 * \return
 * zNURBS3DSignedDistFromPoint() returns the signed distance from \a p to \a nurbs.
 *
 * zNURBS3DPointIsInside() returns the true value if \a p is inside of \a nurbs, or the false value
 * otherwise.
 * \notes
 * The normal vector at parameters (u,v) is the outer product of the derivatives of the position with
 * respect to u and v. The signed distance and the inside check make sense only if \a nurbs is a closed
 * surface and the normal vectors on it are directed outward.
 */
__ZEO_EXPORT double zNURBS3DSignedDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p);
__ZEO_EXPORT bool zNURBS3DPointIsInside(const zNURBS3D *nurbs, const zVec3D *p, double margin);

/*! \brief convert NURBS surface to a polyhedron.
 *
 * zNURBS3DToPH() converts a NURBS surface to a polyhedron.
 * The surface is divided by the number of slices in each axis
 * into triangles.
 * Vertices at the same position, e.g., at poles and on seams of a
 * closed surface, are merged, and triangles without area due to it
 * are removed. Hence, the vertices are not on a grid, and a curve is
 * converted to a polyhedron without faces.
 * \return
 * zNURBS3DToPH() returns a pointer \a ph if it succeeds to
 * convert the polyhedron. If \a nurbs is empty, the weights of the
 * control points are too small, or it fails to allocate memory for
 * the polyhedron, the null pointer is returned.
 */
__ZEO_EXPORT zPH3D *zNURBS3DToPH(const zNURBS3D *nurbs, zPH3D *ph);

/*! \brief create a NURBS surface of revolution.
 *
 * zNURBS3DCreateRevolution() creates a NURBS surface \a nurbs by revolving a profile, which is a NURBS
 * curve of an order \a order with \a n control points in a plane that includes the axis of revolution.
 * \a r, \a z and \a w are arrays of the radii, the heights and the weights of the control points,
 * respectively. All the weights are 1 if the null pointer is given for \a w. \a knot is an array of
 * \a n + \a order + 1 knots. The uniform knots set by zNURBS3DAlloc() are used if it is the null pointer.
 *
 * A point (r,z) on the profile is located by a revolution of angle t at
 *  \a center + r ( \a ax cos t + \a ay sin t ) + z \a az
 * \a ax, \a ay and \a az do not have to be unit vectors. The cross-sections are elliptic if the norms
 * of \a ax and \a ay differ from each other.
 * The first and the second parameters of \a nurbs are along the revolution and the profile, respectively.
 * \return
 * zNURBS3DCreateRevolution() returns a pointer \a nurbs if it succeeds. Otherwise, it returns the null
 * pointer.
 * \notes
 * The normal vectors are directed outward if \a ax, \a ay and \a az are right-handed in this order and
 * the profile goes upward (in the direction of \a az) on the outer side.
 */
__ZEO_EXPORT zNURBS3D *zNURBS3DCreateRevolution(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, const double r[], const double z[], const double w[], int n, int order, const double knot[]);

/*! \brief create a NURBS surface that represents a torus.
 *
 * zNURBS3DCreateTorus() creates a closed NURBS surface \a nurbs that represents a torus. \a center is
 * the center of the torus. \a ax, \a ay and \a az are orthonormal vectors, where \a az is along the
 * axis of revolution. \a rring is the radius of the circle along which the center of the cross-section
 * is revolved, and \a rsection is the radius of the cross-section.
 * \return
 * zNURBS3DCreateTorus() returns a pointer \a nurbs if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zNURBS3D *zNURBS3DCreateTorus(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rring, double rsection);

/* I/O */

#define ZTK_KEY_ZEO_NURBS_UKNOT "uknot"
#define ZTK_KEY_ZEO_NURBS_VKNOT "vknot"
#define ZTK_KEY_ZEO_NURBS_SIZE  "size"
#define ZTK_KEY_ZEO_NURBS_CP    "cp"
#define ZTK_KEY_ZEO_NURBS_SLICE "slice"

/*! \brief read a 3D NURBS from a ZTK format processor.
 *
 * zNURBS3DFromZTK() reads a 3D NURBS \a nurbs from a ZTK format processor \a ztk.
 * \return
 * zNURBS3DFromZTK() returns a pointer \a nurbs if it succeeds. If the knots or the control points are
 * missing or mismatch, \a nurbs becomes empty and the null pointer is returned.
 */
__ZEO_EXPORT zNURBS3D *zNURBS3DFromZTK(zNURBS3D *nurbs, ZTK *ztk);

/*! \brief print information of a 3D NURBS surface out to a file. */
__ZEO_EXPORT void zNURBS3DFPrintZTK(FILE *fp, const zNURBS3D *nurbs);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zNURBS3D::zNURBS3D(){ zNURBS3DInit( this ); }
inline zNURBS3D::zNURBS3D(zNURBS3D &&src) noexcept : zNURBS3D(){ src.moveto( *this ); }
inline zNURBS3D &zNURBS3D::operator=(zNURBS3D &&src) noexcept { return *src.moveto( *this ); }
inline zNURBS3D::~zNURBS3D(){ zNURBS3DDestroy( this ); }
inline zNURBS3D *zNURBS3D::moveto(zNURBS3D &dest) noexcept {
  if( &dest == this ) return &dest;
  zNURBS3DDestroy( &dest );
  for( int i=0; i<2; i++ ){
    dest.param[i] = param[i];
    dest.cpnet.capacity[i] = cpnet.capacity[i];
    dest.cpnet.size[i] = cpnet.size[i];
  }
  dest.cpnet.mode = cpnet.mode;
  dest.cpnet.buf = cpnet.buf;
  zNURBS3DInit( this );
  return &dest;
}
inline zNURBS3D *zNURBS3D::init(){ return zNURBS3DInit( this ); }
inline zNURBS3D *zNURBS3D::alloc(int size1, int size2, int order1, int order2){ zNURBS3D nurbs; return zNURBS3DAlloc( &nurbs, size1, size2, order1, order2 ) ? nurbs.moveto( *this ) : NULL; }
inline zNURBS3D *zNURBS3D::alloc(int size, int _order){ zNURBS3D nurbs; return zNURBS3D1Alloc( &nurbs, size, _order ) ? nurbs.moveto( *this ) : NULL; }
inline void zNURBS3D::destroy(){ zNURBS3DDestroy( this ); }
inline zNURBS3D *zNURBS3D::clone(zNURBS3D *dest) const { zNURBS3D nurbs; return zNURBS3DClone( this, &nurbs ) ? nurbs.moveto( *dest ) : NULL; }
inline zNURBS3D *zNURBS3D::clone(zNURBS3D &dest) const { return clone( &dest ); }
inline zNURBS3D *zNURBS3D::mirror(zNURBS3D *dest, zAxis axis) const { zNURBS3D nurbs; return zNURBS3DMirror( this, &nurbs, axis ) ? nurbs.moveto( *dest ) : NULL; }
inline zNURBS3D *zNURBS3D::mirror(zNURBS3D &dest, zAxis axis) const { return mirror( &dest, axis ); }
inline zNURBS3D *zNURBS3D::xform(const zFrame3D *frame, zNURBS3D *dest) const { return zNURBS3DXform( this, frame, dest ); }
inline zNURBS3D *zNURBS3D::xform(const zFrame3D &frame, zNURBS3D &dest) const { return zNURBS3DXform( this, &frame, &dest ); }
inline zNURBS3D *zNURBS3D::xformInv(const zFrame3D *frame, zNURBS3D *dest) const { return zNURBS3DXformInv( this, frame, dest ); }
inline zNURBS3D *zNURBS3D::xformInv(const zFrame3D &frame, zNURBS3D &dest) const { return zNURBS3DXformInv( this, &frame, &dest ); }
inline int zNURBS3D::order(int i) const { return zNURBS3DOrder( this, i ); }
inline int zNURBS3D::order() const { return zNURBS3DOrder( this, 1 ); }
inline int zNURBS3D::knotNum(int i) const { return zNURBS3DKnotNum( this, i ); }
inline int zNURBS3D::knotNum() const { return zNURBS3D1KnotNum( this ); }
inline double zNURBS3D::knot(int i, int j) const { return zNURBS3DKnot( this, i, j ); }
inline double zNURBS3D::knot(int j) const { return zNURBS3D1Knot( this, j ); }
inline void zNURBS3D::setKnot(int i, int j, double val){ zNURBS3DSetKnot( this, i, j, val ); }
inline void zNURBS3D::setKnot(int j, double val){ zNURBS3D1SetKnot( this, j, val ); }
inline double zNURBS3D::knotS(int i) const { return zNURBS3DKnotS( this, i ); }
inline double zNURBS3D::knotS() const { return zNURBS3D1KnotS( this ); }
inline double zNURBS3D::knotE(int i) const { return zNURBS3DKnotE( this, i ); }
inline double zNURBS3D::knotE() const { return zNURBS3D1KnotE( this ); }
inline double zNURBS3D::knotSlice(int i, int k) const { return zNURBS3DKnotSlice( this, i, k ); }
inline double zNURBS3D::knotSlice(int k) const { return zNURBS3D1KnotSlice( this, k ); }
inline void zNURBS3D::knotNormalize(int i){ zNURBS3DKnotNormalize( this, i ); }
inline void zNURBS3D::knotNormalize(){ zNURBS3D1KnotNormalize( this ); }
inline void zNURBS3D::knotScale(int i, double knot_s, double knot_e){ zNURBS3DKnotScale( this, i, knot_s, knot_e ); }
inline void zNURBS3D::knotScale(double knot_s, double knot_e){ zNURBS3D1KnotScale( this, knot_s, knot_e ); }
inline int zNURBS3D::insertKnot(int axis, double t){ return zNURBS3DInsertKnot( this, axis, t ); }
inline int zNURBS3D::insertKnot(double t){ return zNURBS3D1InsertKnot( this, t ); }
inline bool zNURBS3D::deleteKnot(int axis, int i, double tol){ return zNURBS3DDeleteKnot( this, axis, i, tol ); }
inline bool zNURBS3D::deleteKnot(int i, double tol){ return zNURBS3D1DeleteKnot( this, i, tol ); }
inline int zNURBS3D::slice(int i) const { return zNURBS3DSlice( this, i ); }
inline int zNURBS3D::slice() const { return zNURBS3D1Slice( this ); }
inline void zNURBS3D::setSlice(int nu, int nv){ zNURBS3DSetSlice( this, nu, nv ); }
inline void zNURBS3D::setSlice(int n){ zNURBS3D1SetSlice( this, n ); }
inline int zNURBS3D::cpNum(int i) const { return zNURBS3DCPNum( this, i ); }
inline int zNURBS3D::cpNum() const { return zNURBS3D1CPNum( this ); }
inline double zNURBS3D::weight(int i, int j) const { return zNURBS3DWeight( this, i, j ); }
inline double zNURBS3D::weight(int j) const { return zNURBS3D1Weight( this, j ); }
inline void zNURBS3D::setWeight(int i, int j, double val){ zNURBS3DSetWeight( this, i, j, val ); }
inline void zNURBS3D::setWeight(int j, double val){ zNURBS3D1SetWeight( this, j, val ); }
inline zVec3D *zNURBS3D::cp(int i, int j){ return zNURBS3DCP( this, i, j ); }
inline zVec3D *zNURBS3D::cp(int j){ return zNURBS3D1CP( this, j ); }
inline const zVec3D *zNURBS3D::cp(int i, int j) const { return zNURBS3DCP( this, i, j ); }
inline const zVec3D *zNURBS3D::cp(int j) const { return zNURBS3D1CP( this, j ); }
inline void zNURBS3D::setCP(int i, int j, const zVec3D *val){ zNURBS3DSetCP( this, i, j, val ); }
inline void zNURBS3D::setCP(int j, const zVec3D *val){ zNURBS3D1SetCP( this, j, val ); }
inline void zNURBS3D::setCP(int i, int j, const zVec3D &val){ zNURBS3DSetCP( this, i, j, &val ); }
inline void zNURBS3D::setCP(int j, const zVec3D &val){ zNURBS3D1SetCP( this, j, &val ); }
inline zVec3D *zNURBS3D::vec(double u, double v, zVec3D *p) const { return zNURBS3DVec( this, u, v, p ); }
inline zVec3D *zNURBS3D::vec(double t, zVec3D *p) const { return zNURBS3D1Vec( this, t, p ); }
inline zVec3D *zNURBS3D::vecTSpace(double u, double v, zVec3D *p, zVec3D *n, zVec3D *t1, zVec3D *t2) const { return zNURBS3DVecTSpace( this, u, v, p, n, t1, t2 ); }
inline zVec3D *zNURBS3D::vecTan(double u, double v, zVec3D *p, zVec3D *t1, zVec3D *t2) const { return zNURBS3DVecTan( this, u, v, p, t1, t2 ); }
inline zVec3D *zNURBS3D::vecTan(double t, zVec3D *p, zVec3D *tangent) const { return zNURBS3D1VecTan( this, 0, t, p, tangent ); }
inline zVec3D *zNURBS3D::vecNorm(double u, double v, zVec3D *p, zVec3D *n) const { return zNURBS3DVecNorm( this, u, v, p, n ); }
inline double zNURBS3D::closest(const zVec3D *point, zVec3D *closestpoint, double *u, double *v) const { return zNURBS3DClosest( this, point, closestpoint, u, v ); }
inline double zNURBS3D::closest(const zVec3D &point, zVec3D *closestpoint, double *u, double *v) const { return zNURBS3DClosest( this, &point, closestpoint, u, v ); }
inline double zNURBS3D::signedClosest(const zVec3D *point, zVec3D *closestpoint, double *u, double *v) const { return zNURBS3DSignedClosest( this, point, closestpoint, u, v ); }
inline double zNURBS3D::signedClosest(const zVec3D &point, zVec3D *closestpoint, double *u, double *v) const { return zNURBS3DSignedClosest( this, &point, closestpoint, u, v ); }
inline double zNURBS3D::distanceFromPoint(const zVec3D *point) const { return zNURBS3DDistFromPoint( this, point ); }
inline double zNURBS3D::distanceFromPoint(const zVec3D &point) const { return zNURBS3DDistFromPoint( this, &point ); }
inline double zNURBS3D::signedDistanceFromPoint(const zVec3D *point) const { return zNURBS3DSignedDistFromPoint( this, point ); }
inline double zNURBS3D::signedDistanceFromPoint(const zVec3D &point) const { return zNURBS3DSignedDistFromPoint( this, &point ); }
inline bool zNURBS3D::pointIsInside(const zVec3D *point, double margin) const { return zNURBS3DPointIsInside( this, point, margin ); }
inline bool zNURBS3D::pointIsInside(const zVec3D &point, double margin) const { return zNURBS3DPointIsInside( this, &point, margin ); }
inline zNURBS3D *zNURBS3D::createRevolution(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, const double r[], const double z[], const double w[], int n, int _order, const double knot[]){ zNURBS3D nurbs; return zNURBS3DCreateRevolution( &nurbs, center, ax, ay, az, r, z, w, n, _order, knot ) ? nurbs.moveto( *this ) : NULL; }
inline zNURBS3D *zNURBS3D::createRevolution(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, const double r[], const double z[], const double w[], int n, int _order, const double knot[]){ zNURBS3D nurbs; return zNURBS3DCreateRevolution( &nurbs, &center, &ax, &ay, &az, r, z, w, n, _order, knot ) ? nurbs.moveto( *this ) : NULL; }
inline zNURBS3D *zNURBS3D::createTorus(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rring, double rsection){ zNURBS3D nurbs; return zNURBS3DCreateTorus( &nurbs, center, ax, ay, az, rring, rsection ) ? nurbs.moveto( *this ) : NULL; }
inline zNURBS3D *zNURBS3D::createTorus(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double rring, double rsection){ zNURBS3D nurbs; return zNURBS3DCreateTorus( &nurbs, &center, &ax, &ay, &az, rring, rsection ) ? nurbs.moveto( *this ) : NULL; }
inline zPH3D *zNURBS3D::toPH(zPH3D *ph) const { zPH3DDestroy( ph ); return zNURBS3DToPH( this, ph ); }
inline zNURBS3D *zNURBS3D::fromZTK(ZTK *ztk){ zNURBS3D nurbs; return zNURBS3DFromZTK( &nurbs, ztk ) ? nurbs.moveto( *this ) : NULL; }
inline void zNURBS3D::fprintZTK(FILE *fp) const { zNURBS3DFPrintZTK( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZEO_NURBS3D_H__ */
