/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem2d_disk - 2D disk.
 */

#ifndef __ZEO_ELEM2D_DISK_H__
#define __ZEO_ELEM2D_DISK_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zDisk2D
 * \brief 2D disk class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zDisk2D ){
  zVec2D center;
  double radius;
#ifdef __cplusplus
  zDisk2D();
  zDisk2D *create(const zVec2D *_center, double _radius);
  zDisk2D *create(const zVec2D &_center, double _radius);
  zDisk2D *create(double _radius);
  zDisk2D *from2(const zVec2D *point1, const zVec2D *point2);
  zDisk2D *from2(const zVec2D &point1, const zVec2D &point2);
  zDisk2D *from3(const zVec2D *point1, const zVec2D *point2, const zVec2D *point3);
  zDisk2D *from3(const zVec2D &point1, const zVec2D &point2, const zVec2D &point3);
  double closest(const zVec2D *point, zVec2D *closestpoint) const;
  double closest(const zVec2D &point, zVec2D *closestpoint) const;
  double distanceFromPoint(const zVec2D *point) const;
  double distanceFromPoint(const zVec2D &point) const;
  double signedDistanceFromPoint(const zVec2D *point) const;
  double signedDistanceFromPoint(const zVec2D &point) const;
  bool pointIsInside(const zVec2D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec2D &point, double margin = zTOL) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zDisk2DCenter(disk)      ( &(disk)->center )
#define zDisk2DRadius(disk)      (disk)->radius

#define zDisk2DSetCenter(disk,c) zVec2DCopy( c, zDisk2DCenter(disk) )
#define zDisk2DSetRadius(disk,r) ( zDisk2DRadius(disk) = (r) )

/*! \brief create a 2D disk. */
__ZEO_EXPORT zDisk2D *zDisk2DCreate(zDisk2D *disk, const zVec2D *c, double r);

/*! \brief distance from a 2D point to a disk.
 *
 * zDisk2DClosest() finds the closest point from a 2D point \a p to a disk \a disk, and puts it into
 * \a cp. If \a p is inside of \a disk, \a p itself is the closest point.
 *
 * zDisk2DSignedDistFromPoint() calculates the signed distance from \a p to \a disk, which is negative
 * if \a p is inside of \a disk.
 *
 * zDisk2DDistFromPoint() calculates the distance from \a p to \a disk, which is zero if \a p is
 * inside of \a disk.
 * \return
 * zDisk2DClosest() and zDisk2DDistFromPoint() return the distance from \a p to \a disk.
 * zDisk2DSignedDistFromPoint() returns the signed distance from \a p to \a disk.
 */
__ZEO_EXPORT double zDisk2DClosest(const zDisk2D *disk, const zVec2D *p, zVec2D *cp);
__ZEO_EXPORT double zDisk2DSignedDistFromPoint(const zDisk2D *disk, const zVec2D *p);
__ZEO_EXPORT double zDisk2DDistFromPoint(const zDisk2D *disk, const zVec2D *p);

/*! \brief check if a 2D point is inside of a disk, namely, if the signed distance of the point from
 * the boundary of the disk, which is negative inside, is less than a margin. */
__ZEO_EXPORT bool zDisk2DPointIsInside(const zDisk2D *disk, const zVec2D *v, double margin);

/*! \brief create a 2D disk from two points at both ends of diameter. */
__ZEO_EXPORT zDisk2D *zDisk2DFrom2(zDisk2D *disk, const zVec2D *v1, const zVec2D *v2);

/*! \brief create a 2D disk from three points as a circumcircle of them.
 * It returns the null pointer if the three points are collinear. */
__ZEO_EXPORT zDisk2D *zDisk2DFrom3(zDisk2D *disk, const zVec2D *v1, const zVec2D *v2, const zVec2D *v3);

__END_DECLS

#ifdef __cplusplus
inline zDisk2D::zDisk2D() : radius{0} {}
inline zDisk2D *zDisk2D::create(const zVec2D *_center, double _radius){ return zDisk2DCreate( this, _center, _radius ); }
inline zDisk2D *zDisk2D::create(const zVec2D &_center, double _radius){ return zDisk2DCreate( this, &_center, _radius ); }
inline zDisk2D *zDisk2D::create(double _radius){ return zDisk2DCreate( this, ZVEC2DZERO, _radius ); }
inline zDisk2D *zDisk2D::from2(const zVec2D *point1, const zVec2D *point2){ return zDisk2DFrom2( this, point1, point2 ); }
inline zDisk2D *zDisk2D::from2(const zVec2D &point1, const zVec2D &point2){ return zDisk2DFrom2( this, &point1, &point2 ); }
inline zDisk2D *zDisk2D::from3(const zVec2D *point1, const zVec2D *point2, const zVec2D *point3){ return zDisk2DFrom3( this, point1, point2, point3 ); }
inline zDisk2D *zDisk2D::from3(const zVec2D &point1, const zVec2D &point2, const zVec2D &point3){ return zDisk2DFrom3( this, &point1, &point2, &point3 ); }
inline double zDisk2D::closest(const zVec2D *point, zVec2D *closestpoint) const { return zDisk2DClosest( this, point, closestpoint ); }
inline double zDisk2D::closest(const zVec2D &point, zVec2D *closestpoint) const { return zDisk2DClosest( this, &point, closestpoint ); }
inline double zDisk2D::distanceFromPoint(const zVec2D *point) const { return zDisk2DDistFromPoint( this, point ); }
inline double zDisk2D::distanceFromPoint(const zVec2D &point) const { return zDisk2DDistFromPoint( this, &point ); }
inline double zDisk2D::signedDistanceFromPoint(const zVec2D *point) const { return zDisk2DSignedDistFromPoint( this, point ); }
inline double zDisk2D::signedDistanceFromPoint(const zVec2D &point) const { return zDisk2DSignedDistFromPoint( this, &point ); }
inline bool zDisk2D::pointIsInside(const zVec2D *point, double margin) const { return zDisk2DPointIsInside( this, point, margin ); }
inline bool zDisk2D::pointIsInside(const zVec2D &point, double margin) const { return zDisk2DPointIsInside( this, &point, margin ); }
#endif /* __cplusplus */

/*! \struct zEllips2D
 * \brief 2D ellipse class.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zEllips2D ){
  zVec2D center;
  double radius[2];
#ifdef __cplusplus
  zEllips2D();
  zEllips2D *create(const zVec2D *_center, double radius1, double radius2);
  zEllips2D *create(const zVec2D &_center, double radius1, double radius2);
  zEllips2D *create(double radius1, double radius2);
  zVec2D *closest(const zVec2D *point, zVec2D *closestpoint) const;
  zVec2D *closest(const zVec2D &point, zVec2D *closestpoint) const;
  double distanceFromPoint(const zVec2D *point) const;
  double distanceFromPoint(const zVec2D &point) const;
  double signedDistanceFromPoint(const zVec2D *point) const;
  double signedDistanceFromPoint(const zVec2D &point) const;
  bool pointIsInside(const zVec2D *point, double margin = zTOL) const;
  bool pointIsInside(const zVec2D &point, double margin = zTOL) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zEllips2DCenter(ellips)        ( &(ellips)->center )
#define zEllips2DRadius(ellips,i)      (ellips)->radius[(i)]

#define zEllips2DSetCenter(ellips,c)   zVec2DCopy( c, zEllips2DCenter(ellips) )
#define zEllips2DSetRadius(ellips,i,r) ( zEllips2DRadius(ellips,i) = (r) )

/*! \brief create an ellipse. */
__ZEO_EXPORT zEllips2D *zEllips2DCreate(zEllips2D *ellips, const zVec2D *c, double r1, double r2);

/*! \brief closest point to a 2D point on an ellipse.
 * If the point is inside of the ellipse, the point itself is the closest point. */
__ZEO_EXPORT zVec2D *zEllips2DClosest(const zEllips2D *ellips, const zVec2D *p, zVec2D *cp);

/*! \brief signed distance from a 2D point to an ellipse, which is negative if the point is inside of it. */
__ZEO_EXPORT double zEllips2DSignedDistFromPoint(const zEllips2D *ellips, const zVec2D *p);

/*! \brief distance from a 2D point to an ellipse, which is zero if the point is inside of it. */
__ZEO_EXPORT double zEllips2DDistFromPoint(const zEllips2D *ellips, const zVec2D *p);

/*! \brief check if a 2D point is inside of an ellipse, namely, if the signed distance of the point
 * from the boundary of the ellipse, which is negative inside, is less than a margin. */
__ZEO_EXPORT bool zEllips2DPointIsInside(const zEllips2D *ellips, const zVec2D *p, double margin);

__END_DECLS

#ifdef __cplusplus
inline zEllips2D::zEllips2D() : radius{0,0} {}
inline zEllips2D *zEllips2D::create(const zVec2D *_center, double radius1, double radius2){ return zEllips2DCreate( this, _center, radius1, radius2 ); }
inline zEllips2D *zEllips2D::create(const zVec2D &_center, double radius1, double radius2){ return zEllips2DCreate( this, &_center, radius1, radius2 ); }
inline zEllips2D *zEllips2D::create(double radius1, double radius2){ return zEllips2DCreate( this, ZVEC2DZERO, radius1, radius2 ); }
inline zVec2D *zEllips2D::closest(const zVec2D *point, zVec2D *closestpoint) const { return zEllips2DClosest( this, point, closestpoint ); }
inline zVec2D *zEllips2D::closest(const zVec2D &point, zVec2D *closestpoint) const { return zEllips2DClosest( this, &point, closestpoint ); }
inline double zEllips2D::distanceFromPoint(const zVec2D *point) const { return zEllips2DDistFromPoint( this, point ); }
inline double zEllips2D::distanceFromPoint(const zVec2D &point) const { return zEllips2DDistFromPoint( this, &point ); }
inline double zEllips2D::signedDistanceFromPoint(const zVec2D *point) const { return zEllips2DSignedDistFromPoint( this, point ); }
inline double zEllips2D::signedDistanceFromPoint(const zVec2D &point) const { return zEllips2DSignedDistFromPoint( this, &point ); }
inline bool zEllips2D::pointIsInside(const zVec2D *point, double margin) const { return zEllips2DPointIsInside( this, point, margin ); }
inline bool zEllips2D::pointIsInside(const zVec2D &point, double margin) const { return zEllips2DPointIsInside( this, &point, margin ); }
#endif /* __cplusplus */

#endif /* __ZEO_ELEM2D_DISK_H__ */
