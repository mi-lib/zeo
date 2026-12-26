/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_list - 3D shape: shape list
 */

#ifndef __ZEO_SHAPE3D_LIST_H__
#define __ZEO_SHAPE3D_LIST_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zShape3DListCell & zShape3DList
 * \brief shape list class
 *
 * In C++, the destructor frees all cells of the list, while the shapes are not destroyed.
 * A cell taken out by deleteHead(), deleteTail() or purge() has to be freed by the caller.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zShape3DList, zShape3DListCell, zShape3D* );
struct zShape3DList : public _zShape3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zShape3DList, zShape3DListCell )
  zShape3DListCell *push(zShape3D *shape);
  zShape3D *pop();
  const zVec3D *contigVert(const zVec3D *point, double *distance = NULL) const;
  const zVec3D *contigVert(const zVec3D &point, double *distance = NULL) const;
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  void fprintZTK(FILE *fp = stdout) const;
};
#else
ZEDA_DEF_LIST_CLASS( zShape3DList, zShape3DListCell, zShape3D* );
#endif /* __cplusplus */

__BEGIN_DECLS

#define zShape3DListCellShape(c)      (c)->data
#define zShape3DListCellOptic(c)      zShape3DOptic(zShape3DListCellShape(c))
#define zShape3DListCellSetShape(c,s) ( zShape3DListCellShape(c) = (s) )

#define zShape3DListCellInit(c) do{\
  zListCellInit( c );\
  zShape3DListCellSetShape( c, NULL );\
} while(0)

/*! \brief push and pop a shape from a list.
 *
 * zShape3DListPush() pushes a new shape \a shape to a list of shapes \a list.
 *
 * zShape3DListPop() pops the last shape of \a list.
 *
 * zShape3DListDestroy() destroys a shape list \a list.
 * \notes
 * When \a list includes statically-allocated cells, zShape3DListDestroy() violates the memory segmentation.
 * \return
 * zShape3DListPush() returns a pointer to the pushed cell.
 * zShape3DListPop() returns a pointer to the poped shape.
 * zShape3DListDestroy() returns no value.
 */
__ZEO_EXPORT zShape3DListCell *zShape3DListPush(zShape3DList *list, zShape3D *shape);
__ZEO_EXPORT zShape3D *zShape3DListPop(zShape3DList *list);
#define zShape3DListDestroy(list) zListDestroy( zShape3DListCell, list )

/*! \brief contiguous vertex of and the closest point on a list of 3D shapes to a 3D point.
 *
 * zShape3DListContigVert() finds the closest vertex of polyhedra in a list of shapes \a list to a point
 * \a point. Shapes other than polyhedra are ignored. The distance from \a point to the vertex is stored
 * where \a distance points if it is not the null pointer.
 *
 * zShape3DListClosest() finds the closest point on shapes in \a list from \a point, and puts it into
 * \a closestpoint.
 * \return
 * zShape3DListContigVert() returns a pointer to the found vertex. If no polyhedron is in \a list, it
 * returns the null pointer and sets HUGE_VAL for the distance.
 *
 * zShape3DListClosest() returns the distance from \a point to \a closestpoint. If \a list is empty, it
 * returns HUGE_VAL.
 */
__ZEO_EXPORT const zVec3D *zShape3DListContigVert(const zShape3DList *list, const zVec3D *point, double *distance);
__ZEO_EXPORT double zShape3DListClosest(const zShape3DList *list, const zVec3D *point, zVec3D *closestpoint);

/*! \brief print out a shape list to a file in a ZTK format.
 *
 * zShape3DListCellFPrintZTK() prints out properties of a cell of
 * a shape list \a cell to the current position of a file \a fp
 * in a ZTK format conforming to that of zShape3D.
 *
 * zShape3DListCellPrintZTK() prints out properties of \a cell to
 * the standard output.
 * \return
 * Neither zShape3DListCellFPrintZTK() nor zShape3DListCellPrintZTK()
 * return any values.
 */
__ZEO_EXPORT void zShape3DListCellFPrintZTK(FILE *fp, const zShape3DListCell *cell);
#define zShape3DListCellPrintZTK(c) zShape3DListCellFPrintZTK( stdout, (c) )
__ZEO_EXPORT void zShape3DListFPrintZTK(FILE *fp, const zShape3DList *list);
#define zShape3DListPrintZTK(l) zShape3DListFPrintZTK( stdout, (l) )

__END_DECLS

#ifdef __cplusplus
inline zShape3DList::~zShape3DList(){ this->destroy(); }
inline void zShape3DList::destroy(){ zShape3DListDestroy( this ); }
inline zShape3DListCell *zShape3DList::push(zShape3D *shape){ return zShape3DListPush( this, shape ); }
inline zShape3D *zShape3DList::pop(){ return zShape3DListPop( this ); }
inline const zVec3D *zShape3DList::contigVert(const zVec3D *point, double *distance) const { return zShape3DListContigVert( this, point, distance ); }
inline const zVec3D *zShape3DList::contigVert(const zVec3D &point, double *distance) const { return zShape3DListContigVert( this, &point, distance ); }
inline double zShape3DList::closest(const zVec3D *point, zVec3D *closestpoint) const { return zShape3DListClosest( this, point, closestpoint ); }
inline double zShape3DList::closest(const zVec3D &point, zVec3D *closestpoint) const { return zShape3DListClosest( this, &point, closestpoint ); }
inline void zShape3DList::fprintZTK(FILE *fp) const { zShape3DListFPrintZTK( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_LIST_H__ */
