/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_vec3d_tree - 3D vector tree (kd-tree with k=3).
 */

#ifndef __ZEO_VEC3D_TREE_H__
#define __ZEO_VEC3D_TREE_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVec3DTreeData
 * \brief data of a node of a 3D vector tree
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVec3DTreeData ){
  int id;          /*!< identifier of a tree node */
  zAxis split;     /*!< split axis index */
  zVec3D point;    /*!< spliting vertex */
  zAABox3D region; /*!< region to cover */
};

__BEGIN_DECLS

__ZEO_EXPORT zVec3DTreeData *zVec3DTreeDataInit(zVec3DTreeData *data);

__END_DECLS

/*! \struct zVec3DTree
 * \brief 3D vector tree class
 *
 * zVec3DTree represents a binary tree composed from 3D vectors.
 * It is particularly utilized for the nearest neighbor search.
 * Initialize a tree by zVec3DTreeInit() and then incrementally add 3D vectors by zVec3DTreeAddPoint().
 * The nearest neighbor to a vector in the tree is found by zVec3DTreeNN().
 * The tree is freed by calling zVec3DTreeDestroy().
 * The root of a tree also has a point, and any node represents the subtree under it.
 *
 * In C++, zVec3DTree() initializes an empty tree, to which 3D vectors can be added immediately. The
 * destructor destroys the tree. A tree cannot be copied, while it can be moved. The methods return the
 * same with the corresponding functions, where fromXXX() destroy the previous tree in advance, and
 * vicinity(), toArray() and toList() destroy the previous set of vectors to be output in advance. The
 * set of vectors given to fromXXX() must not refer to those in the tree itself. toData() adds vectors
 * to a set of vectors, which has to be initialized. init() does not free anything.
 * nearestNeighbor(point) returns a pointer to the nearest neighbor, or the null pointer if the tree is
 * empty.
 * \note
 * Nodes other than the root belong to the tree. Do not destroy them.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zVec3DTree ){
  ZEDA_DEF_TREE_CLASS_PROPERTY( zVec3DTree, zVec3DTreeData )
#ifdef __cplusplus
  zVec3DTree();
  zVec3DTree(const zVec3DTree &) = delete;
  zVec3DTree(zVec3DTree &&src) noexcept;
  zVec3DTree &operator=(const zVec3DTree &) = delete;
  ~zVec3DTree();
  zVec3DTree *init();
  void destroy();
  bool isEmpty() const;
  bool isLeaf() const;
  zVec3DTree *addPoint(const zVec3D *point);
  zVec3DTree *addPoint(const zVec3D &point);
  zVec3DTree *addData(zVec3DData *pointdata);
  const zVec3DTree *part(const zVec3D *point) const;
  const zVec3DTree *part(const zVec3D &point) const;
  double nearestNeighbor(const zVec3D *point, zVec3DTree **nn) const;
  double nearestNeighbor(const zVec3D &point, zVec3DTree **nn) const;
  const zVec3D *nearestNeighbor(const zVec3D *point) const;
  const zVec3D *nearestNeighbor(const zVec3D &point) const;
  zVec3DData *vicinity(const zVec3D *point, double radius, zVec3DData *vicinitydata) const;
  zVec3DData *vicinity(const zVec3D &point, double radius, zVec3DData *vicinitydata) const;
  zVec3DTree *fromArray(const zVec3DArray *array);
  zVec3DTree *fromArray(const zVec3DArray &array);
  zVec3DTree *fromList(const zVec3DList *list);
  zVec3DTree *fromList(const zVec3DList &list);
  zVec3DTree *fromData(zVec3DData *pointdata);
  zVec3DArray *toArray(zVec3DArray *array) const;
  zVec3DList *toList(zVec3DList *list) const;
  zVec3DData *toData(zVec3DData *pointdata) const;
  void fprint(FILE *fp = stdout) const;
  void valueFPrint(FILE *fp = stdout) const;
#endif /* __cplusplus */
};

/* zVec3DTreeInit(), zVec3DTreeDestroy() and zVec3DTreeNodeAlloc() */
ZEDA_DEF_TREE_CLASS_METHOD_PROTOTYPE( __ZEO_EXPORT, zVec3DTree, zVec3DTreeData )

__BEGIN_DECLS

/*! \brief add a new 3D point to a 3D vector tree.
 *
 * zVec3DTreeAddPoint() adds a 3D point \a point to a 3D vector tree \a tree.
 * \a point is copied to a node of \a tree.
 */
__ZEO_EXPORT zVec3DTree *zVec3DTreeAddPoint(zVec3DTree *tree, const zVec3D *point);

/*! \brief find the partition in which a 3D point is contained.
 *
 * zVec3DTreePart() finds a partition in which a 3D point \a point is contained of a 3D vector tree \a tree.
 * This function is mainly for debug.
 * \return a pointer to the node found in the tree is returned. If \a tree is empty, \a tree itself is
 * returned.
 */
__ZEO_EXPORT const zVec3DTree *zVec3DTreePart(const zVec3DTree *node, const zVec3D *point);

/*! \brief find the nearest neighbor to a 3D vector in a tree.
 *
 * zVec3DTreeNN() returns the nearest neighbor in a 3D vector tree \a tree to a given 3D vector \a v.
 * The pointer to the node found is stored into \a nn.
 * \return
 * zVec3DTreeNN() returns the distance from \a v to the nearest neighbor. If \a tree is empty, the null
 * pointer is stored into \a nn, and HUGE_VAL is returned.
 */
__ZEO_EXPORT double zVec3DTreeNN(const zVec3DTree *tree, const zVec3D *point, zVec3DTree **nn);

/*! \brief find vicinity of a 3D point in a 3D vector tree.
 *
 * zVec3DTreeVicinity() finds vicinity of a 3D point \a point in a 3D vector tree \a tree.
 * \a radius defines the boundary of the vicinity, which is a sphere with the radius.
 * The result is stored in a list of addresses of 3D vectors \a vicinity, which is empty if \a tree is
 * empty.
 * \return
 * zVec3DTreeVicinity() returns the pointer \a vicinity, if it succeeds. If it fails to
 * allocate memory for the list to store the result, it returns the null pointer.
 */
__ZEO_EXPORT zVec3DData *zVec3DTreeVicinity(const zVec3DTree *tree, const zVec3D *point, double radius, zVec3DData *vicinity);

/*! \brief convert an array of 3D vectors to a 3D vector tree. */
__ZEO_EXPORT zVec3DTree *zVec3DArrayToTree(const zVec3DArray *array, zVec3DTree *tree);

/*! \brief convert a 3D vector tree to an array of 3D vectors. */
__ZEO_EXPORT zVec3DArray *zVec3DTreeToArray(const zVec3DTree *tree, zVec3DArray *array);

/*! \brief convert a 3D vector tree to a 3D vector list. */
__ZEO_EXPORT zVec3DList *zVec3DTreeToList(const zVec3DTree *tree, zVec3DList *list);

/*! \brief convert a 3D vector list to a 3D vector tree. */
__ZEO_EXPORT zVec3DTree *zVec3DListToTree(const zVec3DList *list, zVec3DTree *tree);

/*! \brief add a set of 3D vectors to a 3D vector tree. */
__ZEO_EXPORT zVec3DTree *zVec3DTreeAddData(zVec3DTree *tree, zVec3DData *pointdata);
/*! \brief convert a set of 3D vectors to a 3D vector tree. */
__ZEO_EXPORT zVec3DTree *zVec3DDataToTree(zVec3DData *pointdata, zVec3DTree *tree);
/*! \brief convert a 3D vector tree to a set of 3D vectors. */
__ZEO_EXPORT zVec3DData *zVec3DTreeToData(const zVec3DTree *tree, zVec3DData *data);

/*! \brief print out a 3D vector tree (for debug). */
__ZEO_EXPORT void zVec3DTreeFPrint(FILE *fp, const zVec3DTree *tree);

/*! \brief print out values of a 3D vector tree. */
__ZEO_EXPORT void zVec3DTreeValueFPrint(FILE *fp, const zVec3DTree *tree);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVec3DTree::zVec3DTree(){ zVec3DTreeInit( this ); }
inline zVec3DTree::zVec3DTree(zVec3DTree &&src) noexcept : parent{NULL}, child{src.child[0],src.child[1]}, size{src.size} {
  zCopy( zVec3DTreeData, &src.data, &data );
  zVec3DTreeInit( &src );
}
inline zVec3DTree::~zVec3DTree(){ zVec3DTreeDestroy( this ); }
inline zVec3DTree *zVec3DTree::init(){ return zVec3DTreeInit( this ); }
inline void zVec3DTree::destroy(){ zVec3DTreeDestroy( this ); }
inline bool zVec3DTree::isEmpty() const { return zTreeIsEmpty( this ); }
inline bool zVec3DTree::isLeaf() const { return zTreeIsLeaf( this ); }
inline zVec3DTree *zVec3DTree::addPoint(const zVec3D *point){ return zVec3DTreeAddPoint( this, point ); }
inline zVec3DTree *zVec3DTree::addPoint(const zVec3D &point){ return zVec3DTreeAddPoint( this, &point ); }
inline zVec3DTree *zVec3DTree::addData(zVec3DData *pointdata){ return zVec3DTreeAddData( this, pointdata ); }
inline const zVec3DTree *zVec3DTree::part(const zVec3D *point) const { return zVec3DTreePart( this, point ); }
inline const zVec3DTree *zVec3DTree::part(const zVec3D &point) const { return zVec3DTreePart( this, &point ); }
inline double zVec3DTree::nearestNeighbor(const zVec3D *point, zVec3DTree **nn) const { return zVec3DTreeNN( this, point, nn ); }
inline double zVec3DTree::nearestNeighbor(const zVec3D &point, zVec3DTree **nn) const { return zVec3DTreeNN( this, &point, nn ); }
inline const zVec3D *zVec3DTree::nearestNeighbor(const zVec3D *point) const {
  zVec3DTree *nn;
  zVec3DTreeNN( this, point, &nn );
  return nn ? &nn->data.point : NULL;
}
inline const zVec3D *zVec3DTree::nearestNeighbor(const zVec3D &point) const { return nearestNeighbor( &point ); }
inline zVec3DData *zVec3DTree::vicinity(const zVec3D *point, double radius, zVec3DData *vicinitydata) const {
  zVec3DDataDestroy( vicinitydata );
  return zVec3DTreeVicinity( this, point, radius, vicinitydata );
}
inline zVec3DData *zVec3DTree::vicinity(const zVec3D &point, double radius, zVec3DData *vicinitydata) const { return vicinity( &point, radius, vicinitydata ); }
inline zVec3DTree *zVec3DTree::fromArray(const zVec3DArray *array){ zVec3DTreeDestroy( this ); return zVec3DArrayToTree( array, this ); }
inline zVec3DTree *zVec3DTree::fromArray(const zVec3DArray &array){ return fromArray( &array ); }
inline zVec3DTree *zVec3DTree::fromList(const zVec3DList *list){ zVec3DTreeDestroy( this ); return zVec3DListToTree( list, this ); }
inline zVec3DTree *zVec3DTree::fromList(const zVec3DList &list){ return fromList( &list ); }
inline zVec3DTree *zVec3DTree::fromData(zVec3DData *pointdata){ zVec3DTreeDestroy( this ); return zVec3DDataToTree( pointdata, this ); }
inline zVec3DArray *zVec3DTree::toArray(zVec3DArray *array) const { zVec3DArrayFree( array ); return zVec3DTreeToArray( this, array ); }
inline zVec3DList *zVec3DTree::toList(zVec3DList *list) const { zVec3DListDestroy( list ); return zVec3DTreeToList( this, list ); }
inline zVec3DData *zVec3DTree::toData(zVec3DData *pointdata) const { return zVec3DTreeToData( this, pointdata ); }
inline void zVec3DTree::fprint(FILE *fp) const { zVec3DTreeFPrint( fp, this ); }
inline void zVec3DTree::valueFPrint(FILE *fp) const { zVec3DTreeValueFPrint( fp, this ); }
#endif /* __cplusplus */

#ifdef __cplusplus
inline zVec3DTree *zVec3DData::toTree(zVec3DTree *tree){ return tree->fromData( this ); }
#endif /* __cplusplus */

#endif /* __ZEO_VEC3D_TREE_H__ */
