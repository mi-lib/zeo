/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d_box - 3D box.
 */

#ifndef __ZEO_ELEM3D_BOX_H__
#define __ZEO_ELEM3D_BOX_H__

/* NOTE: never include this header file in user programs. */

#ifdef __cplusplus
ZDECL_STRUCT( zBox3D );
#endif /* __cplusplus */

/*! \struct zAABox3D
 * \brief 3D axis-aligned box class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zAABox3D ){
  zVec3D min; /*!< minimum coordinates */
  zVec3D max; /*!< maximum coordinates */
#ifdef __cplusplus
 public:
  zAABox3D() : min{*ZVEC3DZERO}, max{*ZVEC3DZERO} {}
  double xMin() const;
  double yMin() const;
  double zMin() const;
  double xMax() const;
  double yMax() const;
  double zMax() const;
  double depth() const;
  double width() const;
  double height() const;
  zVec3D center() const;
  zAABox3D *init();
  zAABox3D *create(double _xmin, double _ymin, double _zmin, double _xmax, double _ymax, double _zmax);
  zAABox3D *create(const zVec3D *center, double _depth, double _width, double _height);
  zAABox3D *create(const zVec3D &center, double _depth, double _width, double _height);
  zAABox3D *create(double _depth, double _width, double _height);
  zAABox3D *merge(const zAABox3D *box1, const zAABox3D *box2);
  zAABox3D *merge(const zAABox3D &box1, const zAABox3D &box2);
  zAABox3D *expand(double magnitude, zAABox3D *dest) const;
  zAABox3D *expand(double magnitude, zAABox3D &dest) const;
  zAABox3D *expand(double magnitude);
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  double signedDistanceFromPoint(const zVec3D *point) const;
  double signedDistanceFromPoint(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec3D &point, double margin = zTOL) const;
  double volume() const;
  zVec3D vert(int i) const;
  zAABox3D *enlarge(const zVec3D *v);
  zAABox3D *enlarge(const zVec3D &v);
  void distRangeFromPlane(const zPlane3D *plane, double *dmin, double *dmax) const;
  void distRangeFromPlane(const zPlane3D &plane, double *dmin, double *dmax) const;
  zPlane3D *faceToPlane3D6(zPlane3D plane[6]) const;
  zBox3D *toBox3D(zBox3D *box) const;
  zBox3D toBox3D() const;
  void fprint(FILE *fp = stdout) const;
  void fprintValue(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zAABox3DXMin(box)   (box)->min.c.x
#define zAABox3DYMin(box)   (box)->min.c.y
#define zAABox3DZMin(box)   (box)->min.c.z
#define zAABox3DXMax(box)   (box)->max.c.x
#define zAABox3DYMax(box)   (box)->max.c.y
#define zAABox3DZMax(box)   (box)->max.c.z

#define zAABox3DDepth(box)  ( zAABox3DXMax(box) - zAABox3DXMin(box) )
#define zAABox3DWidth(box)  ( zAABox3DYMax(box) - zAABox3DYMin(box) )
#define zAABox3DHeight(box) ( zAABox3DZMax(box) - zAABox3DZMin(box) )

#define zAABox3DCenter(box,center) zVec3DMid( &(box)->min, &(box)->max, center )

/*! \brief initializea a 3D axis-aligned box */
__ZEO_EXPORT zAABox3D *zAABox3DInit(zAABox3D *box);

/*! \brief createa a 3D axis-aligned box */
__ZEO_EXPORT zAABox3D *zAABox3DCreate(zAABox3D *box, double xmin, double ymin, double zmin, double xmax, double ymax, double zmax);

/*! \brief create a 3D axis-aligned box from its center, depth, width, and height. */
__ZEO_EXPORT zAABox3D *zAABox3DCreateFromSize(zAABox3D *box, const zVec3D *center, double depth, double width, double height);

/*! \brief check if two 3D axis-aligned boxes are equal. */
__ZEO_EXPORT bool zAABox3DEqual(const zAABox3D *box1, const zAABox3D *box2);

/*! \brief copya a 3D axis-aligned box. */
__ZEO_EXPORT zAABox3D *zAABox3DCopy(const zAABox3D *src, zAABox3D *dest);

/*! \brief merge two 3D axis-aligned boxes. */
__ZEO_EXPORT zAABox3D *zAABox3DMerge(zAABox3D *box, const zAABox3D *b1, const zAABox3D *b2);

/*! \brief expand a 3D axis-aligned box. */
__ZEO_EXPORT zAABox3D *zAABox3DExpand(const zAABox3D *src, double magnitude, zAABox3D *dest);

/*! \brief directly expand a 3D axis-aligned box. */
#define zAABox3DExpandDRC(box,magnitude) zAABox3DExpand( box, magnitude, box )

/*! \brief the closest point from a 3D point to a 3D axis-aligned box. */
__ZEO_EXPORT double zAABox3DClosest(const zAABox3D *box, const zVec3D *point, zVec3D *closestpoint);

/*! \brief distance from a point to a 3D axis-aligned box. */
__ZEO_EXPORT double zAABox3DSqrDistFromPoint(const zAABox3D *box, const zVec3D *point);
#define zAABox3DDistFromPoint(box,point) sqrt( zAABox3DSqrDistFromPoint( box, point ) )

/*! \brief signed distance from a point to a 3D axis-aligned box, which is negative inside. */
__ZEO_EXPORT double zAABox3DSignedDistFromPoint(const zAABox3D *box, const zVec3D *point);

/*! \brief check if a point is inside of a 3D axis-aligned box, namely, if the signed distance of the
 * point from the boundary of the box, which is negative inside, is less than a margin. */
__ZEO_EXPORT bool zAABox3DPointIsInside(const zAABox3D *box, const zVec3D *point, double margin);

/*! \brief compute volume of a 3D axis-aligned box. */
__ZEO_EXPORT double zAABox3DVolume(const zAABox3D *box);

/*! \brief get a vertex of a 3D axis-aligned box. */
__ZEO_EXPORT zVec3D *zAABox3DVert(const zAABox3D *box, int i, zVec3D *v);

/*! \brief enlarge a 3D axis-aligned box. */
__ZEO_EXPORT zAABox3D *zAABox3DEnlarge(zAABox3D *aabox, const zVec3D *v);

/*! \brief range of signed distance of a 3D axis-aligned box from a 3D plane.
 *
 * zAABox3DDistRangeFromPlane() computes the minimum and maximum signed distances of points in a
 * 3D axis-aligned box \a box from a 3D plane \a plane, where the distance is positive in front of
 * \a plane. The results are put into \a dmin and \a dmax, respectively.
 * \return
 * zAABox3DDistRangeFromPlane() returns no value.
 */
__ZEO_EXPORT void zAABox3DDistRangeFromPlane(const zAABox3D *box, const zPlane3D *plane, double *dmin, double *dmax);

/*! \brief planes of the six faces of a 3D axis-aligned box.
 *
 * zAABox3DFaceToPlane3D6() creates six planes \a plane of faces of a 3D axis-aligned box \a box,
 * where the normal vectors are directed outward from \a box. plane[2*k] and plane[2*k+1] are the
 * faces on the minimum and maximum sides along the k-th axis (k=0, 1, 2 for x, y, z), respectively.
 * Since the planes refer to the vertices of \a box as their origins, \a box has to be kept while
 * they are used.
 * \return
 * zAABox3DFaceToPlane3D6() returns a pointer \a plane.
 */
__ZEO_EXPORT zPlane3D *zAABox3DFaceToPlane3D6(const zAABox3D *box, zPlane3D plane[6]);

/*! \brief print out a 3D axis-aligned box to a file. */
__ZEO_EXPORT void zAABox3DFPrint(FILE *fp, const zAABox3D *box);
/*! \brief print out a 3D axis-aligned box to a file in a gnuplot-friendly format. */
__ZEO_EXPORT void zAABox3DValueFPrint(FILE *fp, const zAABox3D *box);

__END_DECLS

#ifdef __cplusplus
inline double zAABox3D::xMin() const { return zAABox3DXMin( this ); }
inline double zAABox3D::yMin() const { return zAABox3DYMin( this ); }
inline double zAABox3D::zMin() const { return zAABox3DZMin( this ); }
inline double zAABox3D::xMax() const { return zAABox3DXMax( this ); }
inline double zAABox3D::yMax() const { return zAABox3DYMax( this ); }
inline double zAABox3D::zMax() const { return zAABox3DZMax( this ); }
inline double zAABox3D::depth() const { return zAABox3DDepth( this ); }
inline double zAABox3D::width() const { return zAABox3DWidth( this ); }
inline double zAABox3D::height() const { return zAABox3DHeight( this ); }
inline zVec3D zAABox3D::center() const { zVec3D c; zAABox3DCenter( this, &c ); return c; }
inline zAABox3D *zAABox3D::init(){ return zAABox3DInit( this ); }
inline zAABox3D *zAABox3D::create(double _xmin, double _ymin, double _zmin, double _xmax, double _ymax, double _zmax){ return zAABox3DCreate( this, _xmin, _ymin, _zmin, _xmax, _ymax, _zmax ); }
inline zAABox3D *zAABox3D::create(const zVec3D *center, double _depth, double _width, double _height){ return zAABox3DCreateFromSize( this, center, _depth, _width, _height ); }
inline zAABox3D *zAABox3D::create(const zVec3D &center, double _depth, double _width, double _height){ return zAABox3DCreateFromSize( this, &center, _depth, _width, _height ); }
inline zAABox3D *zAABox3D::create(double _depth, double _width, double _height){ return zAABox3DCreateFromSize( this, ZVEC3DZERO, _depth, _width, _height ); }
inline zAABox3D *zAABox3D::merge(const zAABox3D *box1, const zAABox3D *box2){ return zAABox3DMerge( this, box1, box2 ); }
inline zAABox3D *zAABox3D::merge(const zAABox3D &box1, const zAABox3D &box2){ return zAABox3DMerge( this, &box1, &box2 ); }
inline zAABox3D *zAABox3D::expand(double magnitude, zAABox3D *dest) const { return zAABox3DExpand( this, magnitude, dest ); }
inline zAABox3D *zAABox3D::expand(double magnitude, zAABox3D &dest) const { return zAABox3DExpand( this, magnitude, &dest ); }
inline zAABox3D *zAABox3D::expand(double magnitude){ return zAABox3DExpandDRC( this, magnitude ); }
inline double zAABox3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zAABox3DClosest( this, point, closestpoint ); }
inline double zAABox3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zAABox3DClosest( this, &point, closestpoint ); }
inline double zAABox3D::distanceFromPoint(const zVec3D *point) const { return zAABox3DDistFromPoint( this, point ); }
inline double zAABox3D::distanceFromPoint(const zVec3D &point) const { return zAABox3DDistFromPoint( this, &point ); }
inline double zAABox3D::signedDistanceFromPoint(const zVec3D *point) const { return zAABox3DSignedDistFromPoint( this, point ); }
inline double zAABox3D::signedDistanceFromPoint(const zVec3D &point) const { return zAABox3DSignedDistFromPoint( this, &point ); }
inline bool zAABox3D::pointIsInside(const zVec3D *point, double margin) const { return zAABox3DPointIsInside( this, point, margin ); }
inline bool zAABox3D::pointIsInside(const zVec3D &point, double margin) const { return zAABox3DPointIsInside( this, &point, margin ); }
inline double zAABox3D::volume() const { return zAABox3DVolume( this ); }
inline zVec3D zAABox3D::vert(int i) const { zVec3D v; zAABox3DVert( this, i, &v ); return v; }
inline zAABox3D *zAABox3D::enlarge(const zVec3D *v){ return zAABox3DEnlarge( this, v ); }
inline zAABox3D *zAABox3D::enlarge(const zVec3D &v){ return zAABox3DEnlarge( this, &v ); }
inline void zAABox3D::distRangeFromPlane(const zPlane3D *plane, double *dmin, double *dmax) const { zAABox3DDistRangeFromPlane( this, plane, dmin, dmax ); }
inline void zAABox3D::distRangeFromPlane(const zPlane3D &plane, double *dmin, double *dmax) const { zAABox3DDistRangeFromPlane( this, &plane, dmin, dmax ); }
inline zPlane3D *zAABox3D::faceToPlane3D6(zPlane3D plane[6]) const { return zAABox3DFaceToPlane3D6( this, plane ); }
inline void zAABox3D::fprint(FILE *fp) const { return zAABox3DFPrint( fp, this ); }
inline void zAABox3D::fprintValue(FILE *fp) const { return zAABox3DValueFPrint( fp, this ); }
inline bool operator==(const zAABox3D &box1, const zAABox3D &box2){ return zAABox3DEqual( &box1, &box2 ); }
#endif /* __cpluspls */

/*! \struct zAABox3DList
 * \brief list of 3D axis-aligned boxes.
 *
 * In C++, the destructor frees all cells of the list. A cell taken out by deleteHead(), deleteTail() or
 * purge() has to be freed by the caller.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zAABox3DList, zAABox3DListCell, zAABox3D );
struct zAABox3DList : public _zAABox3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zAABox3DList, zAABox3DListCell )
  zAABox3DListCell *add(const zAABox3D *box);
  zAABox3DListCell *add(const zAABox3D &box);
};
#else
ZEDA_DEF_LIST_CLASS( zAABox3DList, zAABox3DListCell, zAABox3D );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief add a 3D axis-aligned box to a list. */
__ZEO_EXPORT zAABox3DListCell *zAABox3DListAdd(zAABox3DList *list, const zAABox3D *box);

/*! \brief destroy a list of 3D axis-aligned boxes. */
#define zAABox3DListDestroy(list) zListDestroy( zAABox3DListCell, list )

__END_DECLS

#ifdef __cplusplus
inline zAABox3DList::~zAABox3DList(){ this->destroy(); }
inline void zAABox3DList::destroy(){ zAABox3DListDestroy( this ); }
inline zAABox3DListCell *zAABox3DList::add(const zAABox3D *box){ return zAABox3DListAdd( this, box ); }
inline zAABox3DListCell *zAABox3DList::add(const zAABox3D &box){ return zAABox3DListAdd( this, &box ); }
#endif /* __cplusplus */

/*! \struct zBox3D
 * \brief 3D box class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zBox3D ){
  zVec3D edgespan;
  zFrame3D frame;
#ifdef __cplusplus
 public:
  zBox3D() : edgespan{*ZVEC3DZERO}, frame{*ZFRAME3DIDENT} {}
  double span(zAxis axis) const;
  double depth() const;
  double width() const;
  double height() const;
  zVec3D *center();
  const zVec3D *center() const;
  zVec3D *axis(zAxis _axis);
  const zVec3D *axis(zAxis _axis) const;
  zBox3D *init();
  zBox3D *create(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double _depth, double _width, double _height);
  zBox3D *create(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double _depth, double _width, double _height);
  zBox3D *create(const zVec3D *center, double _depth, double _width, double _height);
  zBox3D *create(const zVec3D &center, double _depth, double _width, double _height);
  zBox3D *create(double _depth, double _width, double _height);
  zBox3D *mirror(zBox3D *dest, zAxis axis = zY) const;
  zBox3D *mirror(zBox3D &dest, zAxis axis = zY) const;
  zBox3D *xform(const zFrame3D *frame, zBox3D *dest) const;
  zBox3D *xform(const zFrame3D &frame, zBox3D &dest) const;
  zBox3D *xformInv(const zFrame3D *frame, zBox3D *dest) const;
  zBox3D *xformInv(const zFrame3D &frame, zBox3D &dest) const;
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
  double volume() const;
  zMat3D *baryInertiaMass(double mass, zMat3D *inertia) const;
  zMat3D *baryInertia(double density, zMat3D *inertia) const;
  zVec3D vert(int i) const;
  zAABox3D toAABox3D() const;
  void fprintValue(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zBox3DSpan(b,d)      ( (b)->edgespan.e[(d)] )
#define zBox3DDepth(b)       zBox3DSpan( b, zX )
#define zBox3DWidth(b)       zBox3DSpan( b, zY )
#define zBox3DHeight(b)      zBox3DSpan( b, zZ )
#define zBox3DCenter(b)      zFrame3DPos(&(b)->frame)
#define zBox3DAxis(b,i)      ( &zFrame3DAtt(&(b)->frame)->v[(i)] )

#define zBox3DSetSpan(b,d,l) ( zBox3DSpan(b,d) = (l) )
#define zBox3DSetDepth(b,d)  zBox3DSetSpan( b, zX, d )
#define zBox3DSetWidth(b,w)  zBox3DSetSpan( b, zY, w )
#define zBox3DSetHeight(b,h) zBox3DSetSpan( b, zZ, h )
#define zBox3DSetCenter(b,c) zVec3DCopy( c, zBox3DCenter(b) )
#define zBox3DSetAxis(b,i,a) zVec3DCopy( a, zBox3DAxis(b,i) )

/*! \brief initialization, creation and copy of 3D box.
 *
 * zBox3DInit() initializes a box \a box, setting its center for the original point and volume for zero.
 *
 * zBox3DCreate() creates a box whose center, width, height and depth are \a c, \a w, \a h and \a d,
 * respectively.
 * \a ax, \a ay and \a az are normalized to be the axes of the box. They are expected to be
 * perpendicular with each other, which is not checked.
 *
 * zBox3DCopy() copies a box \a src to the other \a dest.
 * \return
 * Each of zBox3DInit() and zBox3DCreate() returns a pointer \a box.
 * If any of \a ax, \a ay and \a az is zero, or they are parallel or on the same plane, zBox3DCreate()
 * returns the null pointer without modifying \a box.
 * zBox3DCopy() returns a pointer the copied \a dest.
 */
__ZEO_EXPORT zBox3D *zBox3DCreate(zBox3D *box, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height);
#define zBox3DCreateAlign(box,center,depth,width,height) \
  zBox3DCreate( box, center, ZVEC3DX, ZVEC3DY, ZVEC3DZ, depth, width, height )
__ZEO_EXPORT zBox3D *zBox3DInit(zBox3D *box);
__ZEO_EXPORT ZDEF_ALLOC_FUNCTION_PROTOTYPE( zBox3D );
__ZEO_EXPORT zBox3D *zBox3DCopy(const zBox3D *src, zBox3D *dest);
__ZEO_EXPORT zBox3D *zBox3DMirror(const zBox3D *src, zBox3D *dest, zAxis axis);

/*! \brief transform coordinates of a 3D box.
 *
 * zBox3DXform() transforms coordinates of a box \a src by a frame \a f and puts it into \a dest.
 *
 * zBox3DXformInv() transforms \a src by the inverse of a frame \a f and puts it into \a dest.
 * \return
 * zBox3DXform() and zBox3DXformInv() return a pointer \a dest.
 */
__ZEO_EXPORT zBox3D *zBox3DXform(const zBox3D *src, const zFrame3D *frame, zBox3D *dest);
__ZEO_EXPORT zBox3D *zBox3DXformInv(const zBox3D *src, const zFrame3D *frame, zBox3D *dest);

/*! \brief distance from a 3D point to a box.
 *
 * zBox3DClosest() calculates the closest point from a 3D point \a p to a box \a box, and puts it into
 * \a cp. When \a p is inside of \a box, it copies \a p to \a cp.
 *
 * zBox3DSignedClosest() calculates the closest point from \a p on the boundary of \a box, and puts
 * it into \a cp, even if \a p is inside of \a box. If there are multiple closest points, one of
 * them is chosen.
 *
 * zBox3DDistFromPoint() calculates the distance from a 3D point \a p to a box \a box.
 *
 * zBox3DSignedDistFromPoint() calculates the signed distance from \a p to \a box, which is negative
 * if \a p is inside of \a box.
 *
 * zBox3DPointIsInside() checks if a 3D point \a p is inside of a box \a box. \a margin is a margin of
 * the inside area outward from the boundary of \a box. Namely, \a p is regarded to be inside if the
 * signed distance from the boundary, which is negative inside, is less than \a margin.
 * \return
 * zBox3DClosest() and zBox3DDistFromPoint() return the distance from \a p to \a box, which is zero
 * if \a p is inside of \a box.
 * zBox3DSignedClosest() and zBox3DSignedDistFromPoint() return the signed distance from \a p
 * to \a box.
 *
 * zBox3DPointIsInside() returns the true value if \a p is inside of \a box, or the false value otherwise.
 */
__ZEO_EXPORT double zBox3DClosest(const zBox3D *box, const zVec3D *p, zVec3D *cp);
__ZEO_EXPORT double zBox3DSignedClosest(const zBox3D *box, const zVec3D *p, zVec3D *cp);
__ZEO_EXPORT double zBox3DDistFromPoint(const zBox3D *box, const zVec3D *p);
__ZEO_EXPORT double zBox3DSignedDistFromPoint(const zBox3D *box, const zVec3D *p);
__ZEO_EXPORT bool zBox3DPointIsInside(const zBox3D *box, const zVec3D *p, double margin);

/*! \brief volume of a box.
 *
 * zBox3DVolume() calculates the volume of a box \a box.
 * \return
 * zBox3DVolume() returns the calculated volume.
 */
__ZEO_EXPORT double zBox3DVolume(const zBox3D *box);

/*! \brief inertia tensor of a box.
 *
 * zBox3DBaryInertia() calculates the inertia tensor of a box \a box about its barycenter, supposing it
 * is a solid. Its density has to be specified by \a density.
 * zBox3DBaryInertiaMass() calculates the inertia tensor of \a box about its barycenter, where its mass
 * instead of density has to be specified by \a mass.
 * For the both functions, the result is put into \a inertia.
 * \return
 * zBox3DBaryInertia() and zBox3DBaryInertiaMass() return a pointer \a inertia.
 * \sa
 * zBox3DVolume()
 */
__ZEO_EXPORT zMat3D *zBox3DBaryInertiaMass(const zBox3D *box, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zBox3DBaryInertia(const zBox3D *box, double density, zMat3D *inertia);

/*! \brief pick up a vertex of a box.
 *
 * zBox3DVert() gets the \a i'th vertex of a box \a box, and puts it into \a v. The order is according
 * to the figure below.
 *    2----1
 *   /    /|
 *  3----0 |  z
 *  |(6) | 5  |__y
 *  |    |/   /
 *  7----4   x
 * \return
 * zBox3DVert() returns a pointer \a v.
 */
__ZEO_EXPORT zVec3D *zBox3DVert(const zBox3D *box, int i, zVec3D *v);

/*! \brief convert a 3D axis-aligned box to a general box. */
__ZEO_EXPORT zBox3D *zAABox3DToBox3D(const zAABox3D *aab, zBox3D *box);

/*! \brief compute a 3D axis-aligned box of a 3D box. */
__ZEO_EXPORT zAABox3D *zBox3DToAABox3D(const zBox3D *box, zAABox3D *aabox);

/*! \brief print a box out to a file in a plottable format. */
__ZEO_EXPORT void zBox3DValueFPrint(FILE *fp, const zBox3D *box);

__END_DECLS

#ifdef __cplusplus
inline double zBox3D::span(zAxis _axis) const { return zBox3DSpan( this, (int)_axis ); }
inline double zBox3D::depth() const { return zBox3DDepth( this ); }
inline double zBox3D::width() const { return zBox3DWidth( this ); }
inline double zBox3D::height() const { return zBox3DHeight( this ); }
inline zVec3D *zBox3D::center(){ return zBox3DCenter( this ); }
inline const zVec3D *zBox3D::center() const { return zBox3DCenter( this ); }
inline zVec3D *zBox3D::axis(zAxis _axis){ return zBox3DAxis( this, (int)_axis ); }
inline const zVec3D *zBox3D::axis(zAxis _axis) const { return zBox3DAxis( this, (int)_axis ); }
inline zBox3D *zBox3D::init(){ return zBox3DInit( this ); }
inline zBox3D *zBox3D::create(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double _depth, double _width, double _height){ return zBox3DCreate( this, center, ax, ay, az, _depth, _width, _height ); }
inline zBox3D *zBox3D::create(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double _depth, double _width, double _height){ return zBox3DCreate( this, &center, &ax, &ay, &az, _depth, _width, _height ); }
inline zBox3D *zBox3D::create(const zVec3D *center, double _depth, double _width, double _height){ return zBox3DCreateAlign( this, center, _depth, _width, _height ); }
inline zBox3D *zBox3D::create(const zVec3D &center, double _depth, double _width, double _height){ return zBox3DCreateAlign( this, &center, _depth, _width, _height ); }
inline zBox3D *zBox3D::create(double _depth, double _width, double _height){ return zBox3DCreateAlign( this, ZVEC3DZERO, _depth, _width, _height ); }
inline zBox3D *zBox3D::mirror(zBox3D *dest, zAxis axis) const { return zBox3DMirror( this, dest, axis ); }
inline zBox3D *zBox3D::mirror(zBox3D &dest, zAxis axis) const { return zBox3DMirror( this, &dest, axis ); }
inline zBox3D *zBox3D::xform(const zFrame3D *frame, zBox3D *dest) const { return zBox3DXform( this, frame, dest ); }
inline zBox3D *zBox3D::xform(const zFrame3D &frame, zBox3D &dest) const { return zBox3DXform( this, &frame, &dest ); }
inline zBox3D *zBox3D::xformInv(const zFrame3D *frame, zBox3D *dest) const { return zBox3DXformInv( this, frame, dest ); }
inline zBox3D *zBox3D::xformInv(const zFrame3D &frame, zBox3D &dest) const { return zBox3DXformInv( this, &frame, &dest ); }
inline double zBox3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zBox3DClosest( this, point, closestpoint ); }
inline double zBox3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zBox3DClosest( this, &point, closestpoint ); }
inline double zBox3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zBox3DSignedClosest( this, point, closestpoint ); }
inline double zBox3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zBox3DSignedClosest( this, &point, closestpoint ); }
inline double zBox3D::distanceFromPoint(const zVec3D *point) const { return zBox3DDistFromPoint( this, point ); }
inline double zBox3D::distanceFromPoint(const zVec3D &point) const { return zBox3DDistFromPoint( this, &point ); }
inline double zBox3D::signedDistanceFromPoint(const zVec3D *point) const { return zBox3DSignedDistFromPoint( this, point ); }
inline double zBox3D::signedDistanceFromPoint(const zVec3D &point) const { return zBox3DSignedDistFromPoint( this, &point ); }
inline bool zBox3D::pointIsInside(const zVec3D *point, double margin) const { return zBox3DPointIsInside( this, point, margin ); }
inline bool zBox3D::pointIsInside(const zVec3D &point, double margin) const { return zBox3DPointIsInside( this, &point, margin ); }
inline double zBox3D::volume() const { return zBox3DVolume( this ); }
inline zMat3D *zBox3D::baryInertiaMass(double mass, zMat3D *inertia) const { return zBox3DBaryInertiaMass( this, mass, inertia ); }
inline zMat3D *zBox3D::baryInertia(double density, zMat3D *inertia) const { return zBox3DBaryInertia( this, density, inertia ); }
inline zVec3D zBox3D::vert(int i) const { zVec3D v; zBox3DVert( this, i, &v ); return v; }
inline zBox3D *zAABox3D::toBox3D(zBox3D *box) const { return zAABox3DToBox3D( this, box ); }
inline zBox3D zAABox3D::toBox3D() const { zBox3D box; zAABox3DToBox3D( this, &box ); return box; }
inline zAABox3D zBox3D::toAABox3D() const { zAABox3D aabox; zBox3DToAABox3D( this, &aabox ); return aabox; }
inline void zBox3D::fprintValue(FILE *fp) const { zBox3DValueFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZEO_ELEM3D_BOX_H__ */
