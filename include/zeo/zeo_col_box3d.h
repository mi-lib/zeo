/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_box3d - collision checking: axis-aligned box and oriented box.
 */

#ifndef __ZEO_COL_BOX3D_H__
#define __ZEO_COL_BOX3D_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* axis-aligned box */

/*! \brief check if a 3D plane and a 3D axis-aligned box are in collision with each other.
 *
 * zColChkPlaneAABox3D() checks if a 3D plane \a p and a 3D axis-aligned box \a box are in
 * collision with each other within a margin \a margin.
 * \retval true if \a p and \a box are in collision.
 * \retval false if \a p and \a box are not in collision.
 */
__ZEO_EXPORT bool zColChkPlaneAABox3D(const zPlane3D *p, const zAABox3D *box, double margin);

/*! \brief intersection of a plane and an axis-aligned box.
 *
 * zIntersectPlaneAABox3D() finds intersection points between a 3D plane \a p and a 3D
 * axis-aligned box \a box. The results are stored in an array \a ip.
 * \return
 * zIntersectPlaneAABox3D() returns the number of intersection points.
 */
__ZEO_EXPORT int zIntersectPlaneAABox3D(const zPlane3D *p, const zAABox3D *box, zVec3D ip[]);

/*! \brief check if a 3D triangle are in collision with a 3D axis-aligned box.
 *
 * zColChkTriAABox3D() checks if a 3D triangle \a t and a 3D axis-aligned box \a box are in
 * collision with each other within a margin \a margin.
 * \retval true if \a t and \a box are in collision with each other.
 * \retval false if \a t and \a box are not in collision with each other.
 */
__ZEO_EXPORT bool zColChkTriAABox3D(const zTri3D *t, const zAABox3D *box, double margin);

/*! \brief intersection of a 3D triangle and a 3D axis-aligned box.
 *
 * zIntersectTriAABox3D() finds intersection points between a 3D triangle \a t and a 3D
 * axis-aligned box \a box. The results are stored in an array \a ip.
 * \return
 * zIntersectTriAABox3D() returns the number of intersection points.
 */
__ZEO_EXPORT int zIntersectTriAABox3D(const zTri3D *t, const zAABox3D *box, zVec3D ip[]);

/*! \brief check collision between two 3D axis-aligned boxes.
 *
 * zColChkAABox3D() checks if two 3D axis-aligned boxes \a b1 and \a b2 are in collision with each
 * other within a margin \a margin.
 * \retval true if \a b1 and \a b2 are in collision with each other.
 * \retval false if \a b1 and \a b2 are not in collision.
 */
__ZEO_EXPORT bool zColChkAABox3D(const zAABox3D *b1, const zAABox3D *b2, double margin);

/*! \brief intersection of two 3D axis-aligned boxes.
 *
 * zIntersectAABox3D() finds the intersection of two 3D axis-aligned boxes \a box1 and \a box2, and
 * stores it into \a boxcol, which is another 3D axis-aligned box.
 * \return
 * zIntersectAABox3D() returns a pointer \a boxcol if \a box1 and \a box2 are in collision with each
 * other in the sense of zColChkAABox3D() with a zero margin, namely, if they share a volume.
 * Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zAABox3D *zIntersectAABox3D(const zAABox3D *box1, const zAABox3D *box2, zAABox3D *boxcol);

/*! \brief intersection of 3D axis-aligned boxes of two polyhedra.
 *
 * zIntersectPH3DBox() finds the intersection of 3D axis-aligned boxes of two polyhedra \a ph1 and
 * \a ph2, and stores it to \a box, which is another axis-aligned box.
 * \return
 * zIntersectPH3DBox() returns a pointer \a box if the bounding boxes of \a ph1 and \a ph2 intersect
 * in the sense of zIntersectAABox3D(). Otherwise, or if either of \a ph1 and \a ph2 has no vertices,
 * it returns the null pointer.
 */
__ZEO_EXPORT zAABox3D *zIntersectPH3DBox(const zPH3D *ph1, const zPH3D *ph2, zAABox3D *box);

/* box vs box */

/*! \brief check collision between two 3D boxes.
 *
 * zColChkBox3D() checks if a 3D box \a b1 and another \a b2 are in collision with each other
 * within a margin \a margin.
 * \retval true \a b1 and \a b2 are in collision with each other.
 * \retval false \a b1 and \a b2 are not in collision.
 */
__ZEO_EXPORT bool zColChkBox3D(const zBox3D *b1, const zBox3D *b2, double margin);

/* box vs sphere */

/*! \brief check collision between a 3D sphere and a 3D axis-aligned box.
 *
 * zColChkSphereAABox3D() checks if a 3D sphere \a sphere and a 3D axis-aligned box \a box
 * are in collision with each other within a margin \a margin.
 * \retval true if \a sphere and \a box are in collision with each other.
 * \retval false if \a sphere and \a box are not in collision.
 */
__ZEO_EXPORT bool zColChkSphereAABox3D(const zSphere3D *sphere, const zAABox3D *box, double margin);

/*! \brief check collision between a 3D sphere and a 3D box.
 *
 * zColChkSphereBox3D() checks if a 3D sphere \a sphere and a 3D box \a box are in collision
 * with each other within a margin \a margin.
 * \retval true if \a sphere and \a box are in collision with each other.
 * \retval false if \a sphere and \a box are not in collision.
 */
__ZEO_EXPORT bool zColChkSphereBox3D(const zSphere3D *sphere, const zBox3D *box, double margin);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zeo { namespace col {
inline bool check(const zPlane3D *plane, const zAABox3D *box, double margin){ return zColChkPlaneAABox3D( plane, box, margin ); }
inline bool check(const zTri3D *tri, const zAABox3D *box, double margin){ return zColChkTriAABox3D( tri, box, margin ); }
inline bool check(const zAABox3D *box1, const zAABox3D *box2, double margin){ return zColChkAABox3D( box1, box2, margin ); }
inline bool check(const zBox3D *box1, const zBox3D *box2, double margin){ return zColChkBox3D( box1, box2, margin ); }
inline bool check(const zSphere3D *sphere, const zAABox3D *box, double margin){ return zColChkSphereAABox3D( sphere, box, margin ); }
inline bool check(const zSphere3D *sphere, const zBox3D *box, double margin){ return zColChkSphereBox3D( sphere, box, margin ); }
inline int intersect(const zPlane3D *plane, const zAABox3D *box, zVec3D ip[]){ return zIntersectPlaneAABox3D( plane, box, ip ); }
inline int intersect(const zTri3D *tri, const zAABox3D *box, zVec3D ip[]){ return zIntersectTriAABox3D( tri, box, ip ); }
inline zAABox3D *intersect(const zAABox3D *box1, const zAABox3D *box2, zAABox3D *boxcol){ return zIntersectAABox3D( box1, box2, boxcol ); }
inline zAABox3D *intersectBox(const zPH3D *ph1, const zPH3D *ph2, zAABox3D *box){ return zIntersectPH3DBox( ph1, ph2, box ); }
} } /* namespace zeo::col */
#endif /* __cplusplus */

#endif /* __ZEO_COL_BOX3D_H__ */
