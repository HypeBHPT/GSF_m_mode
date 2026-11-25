#include "Solve_PDE.h"

// -------------------------------------------------------------------------------
int Index_Boundary(char grid[], int i, int n)
{
	int N = n -1, i1 = i;
	if(strcmp( grid,"Fourier" ) ==0){
	  if (i1 < 0)  i1 = i1 + n;
	  if (i1 > N) i1 = i1 - n;
	}
	else if(strcmp( grid,"Lobatto")==0){
	  if (i1 < 0)  i1 = -i1;
	  if (i1 > N) i1 = 2*N-i1;
	}
	else if(strcmp( grid,"Gauss")==0){
	  if (i1 < 0)  i1 = -(i1+1);
	  if (i1 > N) i1 = 2*N+1-i1;
	}
	else if(strcmp( grid,"Radau_RHS" ) ==0){
	  if (i1 < 0)  i1 = -i1;
	  if (i1 > N) i1 = 2*N+1-i1;
	}
	else if(strcmp( grid,"Radau_LHS" ) ==0){
	  if (i1 < 0)  i1 = -i1;
	  if (i1 > N) i1 = 2*N+1-i1;
	}
	else{
	  printf("Error in Index_Boundary: argument has to be: Radau_RHS / Radau_LHS / Gauss/ Lobatto/ Fourier\n grid was: %s\n", grid);
	  exit(1);
	}
	
	return i1;
}
// -------------------------------------------------------------------------------
void Get_Index_Arrays(parameters *par)
{
	int iDom;

	(*par).n1n2[0] = 0;
	for(iDom=0; iDom<nDom; iDom++){
		(*par).n1[iDom] = total_grid_points((*par).grid_1[iDom], (*par).N1[iDom]);
		(*par).n2[iDom] = total_grid_points((*par).grid_2[iDom], (*par).N2[iDom]);
		(*par).n1n2[iDom+1] = (*par).n1n2[iDom] + (*par).n1[iDom]*(*par).n2[iDom];
	}

	return;
}
//---------------------------------------------------------------
int Index(parameters *par, int iDom, int iField, int j1, int j2){
  
  int n1=(*par).n1[iDom], n2=(*par).n2[iDom], n1n2=(*par).n1n2[iDom],
  		i1= Index_Boundary((*par).grid_1[iDom], j1, n1),
  		i2= Index_Boundary((*par).grid_2[iDom], j2, n2);

  		int II;
  		// if (n1<=n2) 
  			II = i1 +i2*n1 + n1n2;
  		// else  II = i2 + i1*n2 + n1n2;

  return iField + nFields*II;
}
//-------------------------------------------------------------------------------------------
void Get_Indices_From_Index(parameters *par, int indx, int *idom, int *If, int *i, int *j)
{
  
	int na, nb, n;
  *idom=nDom;
  while(indx < nFields*(*par).n1n2[*idom])	*idom -=1;  

  if(*idom<nDom){
  	int n1=(*par).n1[*idom];//,n2=(*par).n2[*idom];
  	na = indx - nFields*(*par).n1n2[*idom];
  	
  	// if(n1> n2){  		
  	// 	n=n2;
  	// 	*i = na/(nFields*n);
  	// 	nb = na - nFields*n*(*i);
  	// 	*j = nb/nFields;
  	// 	*If = nb - nFields*(*j);
  	// }
  	// else{
  		n=n1;
  		*j    = na/(nFields*n);
  		nb    = na - nFields*n*(*j);
  		*i    = nb/(nFields);
  		*If = nb - nFields*(*i);
  	// }


  }

 

  return;      	
}
//-------------------------------------------------------------------------------------------
// REVERSE CUTHILL-MCKEE ORDERING
// The FD Jacobian J_FD is stored row-wise in storage indices (Index(...)), with
// ncols[row] non-vanishing entries in columns cols[row][0..ncols[row]-1].
// Get_RCM_Ordering returns a permutation that minimises the bandwidth of J_FD:
//   n_of_Index[Indx] = new position (offset 0);  Index_of_n[n] = storage index
// The graph used is the symmetrised pattern (J_FD + J_FD^T), as usual for RCM.
//-------------------------------------------------------------------------------------------
static int RCM_BFS_Levels(int start, int *adj_ptr, int *adj, int *degree, int *stamp, int stamp_val, int *queue, int *last_node)
{	// Breadth-first search from start; returns the eccentricity (number of levels - 1) and,
	// in last_node, the node of minimal degree in the last level
	int head=0, tail=0, level_start, level_end, ecc=-1, v, k, w;

	queue[tail++] = start;
	stamp[start]  = stamp_val;
	while(head < tail){
		level_start = head;
		level_end   = tail;
		ecc++;
		for(; head<level_end; head++){
			v = queue[head];
			for(k=adj_ptr[v]; k<adj_ptr[v+1]; k++){
				w = adj[k];
				if(stamp[w] != stamp_val){
					stamp[w] = stamp_val;
					queue[tail++] = w;
				}
			}
		}
		if(head == tail){ // last level: [level_start, level_end)
			*last_node = queue[level_start];
			for(k=level_start; k<level_end; k++)
				if(degree[queue[k]] < degree[*last_node]) *last_node = queue[k];
		}
	}
	return ecc;
}
//-------------------------------------------------------------------------------------------
void Get_RCM_Ordering(int n, int *ncols, int **cols, int *n_of_Index, int *Index_of_n)
{
	int i, k, r, c, v, w, nnz, head, tail, n_ordered, start, cand, ecc, ecc_new, stamp_val=0,
		*adj_ptr, *adj, *degree, *stamp, *visited, *queue, *order, *fill;

	// ---- Symmetrised adjacency in compressed row storage (duplicates removed) ----
	degree = ivector(0, n-1);	fill0_ivector(degree, 0, n);
	for(r=0; r<n; r++){
		for(k=0; k<ncols[r]; k++){
			c = cols[r][k];
			if(c==r) continue;
			degree[r]++;
			degree[c]++;
		}
	}
	adj_ptr = ivector(0, n);
	adj_ptr[0] = 0;
	for(i=0; i<n; i++) adj_ptr[i+1] = adj_ptr[i] + degree[i];
	nnz = adj_ptr[n];
	adj  = ivector(0, maximum2(nnz,1)-1);
	fill = ivector(0, n-1);
	for(i=0; i<n; i++) fill[i] = adj_ptr[i];
	for(r=0; r<n; r++){
		for(k=0; k<ncols[r]; k++){
			c = cols[r][k];
			if(c==r) continue;
			adj[fill[r]++] = c;
			adj[fill[c]++] = r;
		}
	}

	stamp = ivector(0, n-1);
	for(i=0; i<n; i++) stamp[i] = -1;
	// remove duplicates (an entry (r,c) and (c,r) gives the edge twice)
	for(i=0; i<n; i++){
		int kk = adj_ptr[i];
		for(k=adj_ptr[i]; k<adj_ptr[i+1]; k++){
			w = adj[k];
			if(stamp[w] != i){
				stamp[w] = i;
				adj[kk++] = w;
			}
		}
		degree[i] = kk - adj_ptr[i];
	}
	// compact
	{
		int kk = 0, k0;
		for(i=0; i<n; i++){
			k0 = adj_ptr[i];
			adj_ptr[i] = kk;
			for(k=0; k<degree[i]; k++) adj[kk++] = adj[k0+k];
		}
		adj_ptr[n] = kk;
	}

	// ---- Cuthill-McKee, component by component ----
	visited = ivector(0, n-1);	fill0_ivector(visited, 0, n);
	queue   = ivector(0, n-1);
	order   = ivector(0, n-1);
	for(i=0; i<n; i++) stamp[i] = -1;

	n_ordered = 0;
	while(n_ordered < n){
		// unvisited node of minimal degree
		start = -1;
		for(i=0; i<n; i++)
			if(!visited[i] && (start<0 || degree[i]<degree[start])) start = i;

		// pseudo-peripheral node (George-Liu)
		ecc = RCM_BFS_Levels(start, adj_ptr, adj, degree, stamp, stamp_val++, queue, &cand);
		while(1){
			ecc_new = RCM_BFS_Levels(cand, adj_ptr, adj, degree, stamp, stamp_val++, queue, &w);
			if(ecc_new <= ecc) break;
			ecc   = ecc_new;
			start = cand;
			cand  = w;
		}

		// breadth-first numbering, neighbours by increasing degree
		head = tail = n_ordered;
		order[tail++]  = start;
		visited[start] = 1;
		while(head < tail){
			v = order[head++];
			int first = tail;
			for(k=adj_ptr[v]; k<adj_ptr[v+1]; k++){
				w = adj[k];
				if(!visited[w]){
					visited[w] = 1;
					order[tail++] = w;
				}
			}
			// insertion sort of the new nodes by degree
			for(i=first+1; i<tail; i++){
				int key = order[i], j = i-1;
				while(j>=first && degree[order[j]] > degree[key]){
					order[j+1] = order[j];
					j--;
				}
				order[j+1] = key;
			}
		}
		n_ordered = tail;
	}

	// ---- Reverse ----
	for(i=0; i<n; i++){
		Index_of_n[i] = order[n-1-i];
		n_of_Index[Index_of_n[i]] = i;
	}

	free_ivector(degree,  0, n-1);
	free_ivector(adj_ptr, 0, n);
	free_ivector(adj,     0, maximum2(nnz,1)-1);
	free_ivector(fill,    0, n-1);
	free_ivector(stamp,   0, n-1);
	free_ivector(visited, 0, n-1);
	free_ivector(queue,   0, n-1);
	free_ivector(order,   0, n-1);

	return;
}
