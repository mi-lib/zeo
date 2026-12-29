/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_ph3d_list - list of polyhedra.
 */

#ifndef __ZEO_PH3D_LIST_H__
#define __ZEO_PH3D_LIST_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zPH3DList
 * \brief list of 3D polyhedra.
 *
 * In C++, the destructor frees all cells of the list and polyhedra of them.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zPH3DList, zPH3DListCell, zPH3D );
struct zPH3DList : public _zPH3DList {
  ZEO_LIST_DEF_CLASS_METHOD( zPH3DList, zPH3DListCell )
};
#else
ZEDA_DEF_LIST_CLASS( zPH3DList, zPH3DListCell, zPH3D );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief destroy a list of 3D polyhedra.
 *
 * zPH3DListDestroy() destroys a list of 3D polyhedra \a list and all polyhedra in it.
 */
__ZEO_EXPORT void zPH3DListDestroy(zPH3DList *list);

__END_DECLS

#ifdef __cplusplus
inline zPH3DList::~zPH3DList(){ this->destroy(); }
inline void zPH3DList::destroy(){ zPH3DListDestroy( this ); }
#endif /* __cplusplus */

#endif /* __ZEO_PH3D_LIST_H__ */
