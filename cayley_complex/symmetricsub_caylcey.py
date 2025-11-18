import numpy as np 
from scipy import sparse
import random 
from typing import Any, Callable, Dict, List, Optional, Type, Union


class SymmetricSubgroup():


    def __init__(self):
        self.groupstruct = np.array([[self.dot(i, j) for j in range(20)] for i in range(20)], dtype=int)
        self.grouporder = 20


    
    def multiply(self,
                 a,
                 b,
                 c,
                 d):
        '''
        t^a s^b t^c s^d = t^first s^second
        Return [first, second] 
        '''
        first = ((3**b)*c + a) % 5
        second = (b + d) % 4
        #print("t^{} s^{} times t^{} s^{} = t^{} s^{}".format(a,b,c,d,first,second))
        return [first, second]
    
    def dot(self,
            n,
            m):
        a = int(n/4)
        b = n % 4
        c = int(m/4)
        d = m % 4
        i, j = self.multiply(a,b,c,d)
        return i*4 + j
    
    def inverse(self,
                n):
        a = int(n/4)
        b = n % 4
        d = (-1 * b)  % 4
        if b == 0:
            c = (-1 * a) % 5
        elif b == 1:
            c = [0,3,1,4,2][a]
        elif b == 2:
            c = [0,1,2,3,4][a]
        elif b == 3:
            c = [0,2,4,1,3][a]
        else:
            print("error")
            raise Exception
        #print("t^{} s^{} [{}] inverse is t^{} s^{} [{}]".format(a,b,n,c,d,4*c+d))
        return 4*c + d
    
# A = <1,10,14,3,10,14>
# B = <7,10,18,9,10,18>
    
    
class SubSncomplexLRCayley(SymmetricSubgroup):
    def __init__(self,
                 Agenlabels: list,
                 Bgenlabels: list):
        super().__init__()

        self.Agenlabels = Agenlabels
        self.Bgenlabels = Bgenlabels
        self.left_edges, self.right_edges = self.build_edges()
        if len(self.left_edges) != self.grouporder * len(self.Agenlabels):
            print('edge nnumbers do not match')
            raise ValueError
        if len(Agenlabels) != len(Bgenlabels):
            print('left and right genertors do not match')
            raise ValueError
        self.basedegree = len(self.Agenlabels)
        for i in range(self.basedegree):
            lst_a = []
            lst_b = []
            for j in range(self.basedegree):
                if self.groupstruct[self.Agenlabels[i]][self.Agenlabels[j]] == 0:
                    lst_a.append(j)
                if self.groupstruct[self.Bgenlabels[i]][self.Bgenlabels[j]] == 0:
                    lst_b.append(j)
            # print(lst_a)
            if len(lst_a) == 0: 
                print(f'{i}th element in A (left) generator sets does not contain an inverse')
                raise ValueError
            if len(lst_b) ==0:
                print(f'{i}th element in B (right) generator sets does not contain an inverse')
                raise ValueError

        
        print('initilization success: input groups and generator sets match requirements')


    def find_inverse(self,
                     a: int, 
                     lst: list):
        for i, aa in enumerate(lst): 
            element = self.groupstruct[aa][a]
            if element == 0:
                return i  
                

        
    
    def build_edges(self):

        left_edges = []
        right_edges = []
        for g in range(self.grouporder):

            for i, a in enumerate(self.Agenlabels):
                left_edges.append((g, self.groupstruct[a][g], i))
            for j, b in enumerate(self.Bgenlabels):
                right_edges.append((g, self.groupstruct[g][b], j))
        return left_edges, right_edges
    
    def rightedge2faces(self,
                        HA: np.array,
                        ma: int,
                        reshape:bool=False):
        
        mat = np.zeros((ma, 2 * len(self.right_edges), self.basedegree * len(self.right_edges)), dtype=int)

        for i in range(self.basedegree):
            generator = self.Agenlabels[i]
            matrix1 = np.zeros((2 * len(self.right_edges), self.basedegree * len(self.right_edges)), dtype=int)
            for j in range(len(self.right_edges)):
                edge = self.right_edges[j]
                h0dex = self.groupstruct[generator][edge[0]]
                h1dex = self.groupstruct[generator][edge[1]]
                edgeidx = edge[0] * self.basedegree + edge[2]

                destedge = len(self.right_edges) + h0dex * self.basedegree + edge[2]

                faceidx = edge[0] * self.basedegree * self.basedegree + i * self.basedegree + edge[2] # ordering: [g, a, b]

                if (h0dex, h1dex, edge[2]) in self.right_edges:

                    matrix1[edgeidx, faceidx] =1
                    matrix1[destedge, faceidx] =1
                else: 
                    print('found an anomly: there right edge is mistaken')
            
            
            matrix1 = np.einsum('a, ef -> aef', HA[i], matrix1)

            mat += matrix1
        if reshape:
            return mat.reshape((ma * 2 * len(self.right_edges), self.basedegree * len(self.right_edges)))
        else:
            return mat
        

    def leftedge2faces(self,
                        HB: np.array,
                        mb:int,
                        reshape:bool=False):
        
        mat = np.zeros((mb, 2 * len(self.left_edges), self.basedegree * len(self.left_edges)), dtype=int)

        for i in range(self.basedegree):
            generator = self.Bgenlabels[i]
            matrix1 = np.zeros((2 * len(self.left_edges), self.basedegree * len(self.left_edges)), dtype=int)
            for j in range(len(self.left_edges)):
                edge = self.left_edges[j]
                h0dex = self.groupstruct[edge[0]][generator]
                h1dex = self.groupstruct[edge[1]][generator]
                edgeidx = edge[0] * self.basedegree + edge[2]

                destedge = len(self.left_edges) + h0dex * self.basedegree + edge[2]

                faceidx = edge[0] * self.basedegree * self.basedegree + edge[2] * self.basedegree + i # ordering: [g, a, b]

                if (h0dex, h1dex, edge[2]) in self.left_edges:

                    matrix1[edgeidx, faceidx] =1
                    matrix1[destedge , faceidx] =1
                else: 
                    print('found an anomly: there left edge is mistaken')
            
            
            matrix1 = np.einsum('b, ef -> bef', HB[i], matrix1)

            mat += matrix1
        if reshape:
            return mat.reshape((2 * len(self.left_edges) * mb, self.basedegree * len(self.left_edges)))
        else:
            return mat 
        
    
    # def leftedges2vertex(self,
    #                      HA: np.array,
    #                      ma: int, 
    #                      mb: int):
        
    #     mat = np.zeros((ma, 4 * self.grouporder, 2 * len(self.left_edges)), dtype=int)

    #     for i in range(len(self.Agenlabels)):
    #         generator = self.Agenlabels[i]
    #         matrix1 = np.zeros((2 * self.grouporder, 2 * len(self.left_edges)), dtype=int)
    #         matrix2 = np.zeros((2 * self.grouporder, 2 * len(self.left_edges)), dtype=int)
    #         for j in range(self.grouporder):
    #             h = self.groupstruct[generator][j]
    #             matrix1[j, j * self.basedegree + i] =1
    #             matrix1[self.grouporder + h,  j* self.basedegree + i]=1
    #             matrix2[j, len(self.left_edges) + j * self.basedegree + i] =1
    #             matrix2[self.grouporder + h, len(self.left_edges) + j* self.basedegree + i]=1
    #         # matrix1 = np.vstack((matrix1, matrix1))
    #         # print(f'matrix1 shape before {matrix1.shape}')
    #         matrix1 = np.einsum('a, ve -> ave', HA[i], matrix1)
    #         # print(f'matrix1 shape after {matrix1.shape}')
    #         matrix2 = np.einsum('a, ve -> ave', HA[(i + int(self.basedegree / 2)) % self.basedegree], matrix2)
    #         # matrix2 = np.einsum('a, ve -> ave', HA[i], matrix2)
    #         mat += np.vstack((matrix1, matrix1))
    #     idb = np.eye(mb, dtype=int)
    #     mat =np.einsum('ij, ave -> aivje', idb, mat)
    #     return mat.reshape((ma * mb * 4 * self.grouporder, ma * 2 * len(self.left_edges)))


    def leftedges2vertex(self,
                         HA: np.array,
                         ma: int, 
                         mb: int,
                         reshape:bool=False):
        
        mat = np.zeros((2 * len(self.left_edges), 4 * self.grouporder,ma), dtype=int)
        for j in range(len(self.left_edges)):
            edge = self.left_edges[j]
            edgeidx = edge[0] * self.basedegree + edge[2]
            matrix = np.zeros((2 * len(self.left_edges), 4 * self.grouporder), dtype=int)
            matrix[edgeidx, edge[0]] =1 
            matrix[edgeidx, edge[1] + self.grouporder] =1
            matrix[edgeidx + len(self.left_edges), edge[0] + 2 * self.grouporder] =1
            matrix[edgeidx + len(self.left_edges), edge[1] + 3 * self.grouporder] =1
            # for i in range(self.basedegree):
            #     generator = self.Bgenlabels[i]
            #     h0idx = self.groupstruct[edge[0]][generator]
            #     h1idx = self.groupstruct[edge[1]][generator]
            #     destedgeidx = h0idx * self.basedegree + edge[2]
            #     matrix[edgeidx, edge[0]] =1
            #     matrix[edgeidx, edge[1] + self.grouporder]=1
            #     # matrix[len(self.left_edges)+edgeidx, edge[0] + 2 * self.grouporder]=1
            #     # matrix[len(self.left_edges)+edgeidx, edge[0] + 3 * self.grouporder]=1
            #     matrix[len(self.left_edges)+ destedgeidx, h0idx + 2 * self.grouporder]=1
            #     matrix[len(self.left_edges)+destedgeidx, h1idx + 3 * self.grouporder]=1
            #     # matrix[destedgeidx, h0idx ]=1
            #     # matrix[destedgeidx, h1idx +  self.grouporder]=1
    
            matrix = np.einsum('ev,a -> eva', matrix, HA[edge[2]])

            mat +=  matrix
        if np.all(mat ==0):
            print(f'some bug resulting values not being recorded')
            raise ValueError
            
        idB = np.eye(mb, dtype=int)
        mat = np.einsum('ij, eva-> eivaj', idB, mat)

        if reshape:
            return mat.reshape((2 * len(self.left_edges) * mb, 4 * self.grouporder * ma * mb ))
        else:
            return mat
    

    def vertex2leftedges(self,
                    HA: np.array,
                    ma: int, 
                    mb: int,
                    reshape:bool=False):
        
        mat = np.zeros((2 * len(self.left_edges), 4 * self.grouporder,ma), dtype=int)
        for i in range(len(self.Agenlabels)):
            generator = self.Agenlabels[i]
            matrix1 = np.zeros((2 * len(self.left_edges), 4 * self.grouporder), dtype=int)
            # matrix2 = np.zeros((2 * self.grouporder, 2 * len(self.left_edges)), dtype=int)
            for j in range(self.grouporder):
                h = self.groupstruct[generator][j]
                matrix1[j * self.basedegree + i, j ] =1
                matrix1[j* self.basedegree + i, self.grouporder + h]=1
                matrix1[len(self.left_edges) +j * self.basedegree + i, 2 * self.grouporder + j]=1
                matrix1[len(self.left_edges) +j * self.basedegree + i, 3 * self.grouporder + h]=1
                # matrix2[j, len(self.left_edges) + j * self.basedegree + i] =1
                # matrix2[self.grouporder + h, len(self.left_edges) + j* self.basedegree + i]=1
            # matrix1 = np.vstack((matrix1, matrix1))
            # print(f'matrix1 shape before {matrix1.shape}')
            matrix1 = np.einsum('a, ev -> eva', HA[i], matrix1)
            # print(f'matrix1 shape after {matrix1.shape}')
            # matrix2 = np.einsum('a, ve -> ave', HA[(i + int(self.basedegree / 2)) % self.basedegree], matrix2)
            # matrix2 = np.einsum('a, ve -> ave', HA[i], matrix2)
            mat += matrix1
        idb = np.eye(mb, dtype=int)
        mat =np.einsum('ij, eva -> ievaj', idb, mat)

        if reshape:
            return mat.reshape((2 * len(self.left_edges) * mb, 4 * self.grouporder * ma * mb ))
        else:
            return mat 

    def rightedges2vertex(self,
                          HB: np.array,
                          ma: int,
                          mb: int, 
                          reshape:bool=False):
        
        mat = np.zeros((2 * len(self.right_edges), 4 * self.grouporder,mb), dtype=int)

        
        for j in range(len(self.right_edges)): 
            edge = self.right_edges[j]
            edgeidx = edge[0] * self.basedegree + edge[2]
            matrix = np.zeros((2 * len(self.right_edges), 4 * self.grouporder), dtype=int)
            matrix[edgeidx, edge[0]] =1 
            matrix[edgeidx, edge[1] + 2 * self.grouporder] =1
            matrix[edgeidx + len(self.left_edges), edge[0] +  self.grouporder] =1
            matrix[edgeidx + len(self.left_edges), edge[1] + 3 * self.grouporder] =1
            # for i in range(self.basedegree):
            #     generator = self.Agenlabels[i]
            #     h0idx = self.groupstruct[generator][edge[0]]
            #     h1idx = self.groupstruct[generator][edge[1]]
            #     destedgeidx = h0idx * self.basedegree + edge[2]
            #     matrix[edgeidx, edge[0]] =1
            #     matrix[edgeidx, edge[1] + 2 * self.grouporder]=1
            #     # matrix[len(self.right_edges)+edgeidx, edge[0] + 2 * self.grouporder]=1
            #     # matrix[len(self.right_edges)+edgeidx, edge[0] + 3 * self.grouporder]=1
            #     matrix[len(self.right_edges)+destedgeidx, h0idx + self.grouporder]=1
            #     matrix[len(self.right_edges)+destedgeidx, h1idx + 3 * self.grouporder]=1
            #     # matrix[destedgeidx, h0idx ]=1
            #     # matrix[destedgeidx, h1idx +  self.grouporder]=1
            matrix = np.einsum('ev,b -> evb', matrix, HB[edge[2]])
            mat += matrix
        if np.all(mat ==0):
            print(f'some bug resulting values not being recorded')
        
        idA = np.eye(ma, dtype=int)

        mat = np.einsum('ij, evb-> ievjb', idA, mat)
        if reshape:
            return mat.reshape((2 * len(self.left_edges) * ma, 4 * self.grouporder * ma * mb ))
        else:
            return mat
    


    def vectex2rightedges(self,
                          HB:np.array,
                          ma: int, 
                          mb: int,
                          reshape: bool=False
                          ):
        
        mat = np.zeros((2 * len(self.right_edges), 4 * self.grouporder,mb), dtype=int)

        for i in range(len(self.Bgenlabels)):
            generator = self.Bgenlabels[i]
            matrix1 = np.zeros((2 * len(self.left_edges), 4* self.grouporder), dtype=int)
            # matrix2 = np.zeros((2 * self.grouporder, 2 * len(self.left_edges)), dtype=int)
            for j in range(self.grouporder):
                h = self.groupstruct[j][generator]
                matrix1[j * self.basedegree + i, j] =1
                matrix1[j* self.basedegree + i, 2 * self.grouporder + h]=1
                matrix1[len(self.right_edges)+ j * self.basedegree + i, self.grouporder + j] =1
                matrix1[len(self.right_edges)+ j* self.basedegree + i, 3 * self.grouporder + h]=1
                # matrix2[j, len(self.left_edges) + j * self.basedegree + i] =1
                # matrix2[self.grouporder + h, len(self.left_edges) + j* self.basedegree + i]=1
            # matrix1 = np.vstack((matrix1, matrix1))
            matrix1 = np.einsum('b, ev -> evb', HB[i], matrix1)
            # matrix2 = np.einsum('b, ve -> bve', HB[(i + int(self.basedegree / 2)) % self.basedegree], matrix2)
            # matrix2 = np.einsum('b, ve -> bve', HB[i], matrix2) # not requiring the inverse
            mat += matrix1
        ida = np.eye(ma, dtype=int)
        mat =np.einsum('ij, evb -> ievjb', ida, mat)

        if reshape:
            return mat.reshape((2 * len(self.left_edges) * ma, 4 * self.grouporder * ma * mb ))
        else:
            return mat
        

    def vertices2faces(self,
                       HA:np.array,
                       HB:np.array,
                       ma:int,
                       mb:int,
                       reshape:bool=False):
        mat1 = np.zeros(((self.basedegree **2) * self.grouporder, 2 * self.grouporder, ma, mb), dtype=int)
        mat2 = np.zeros(((self.basedegree **2) * self.grouporder, 2 * self.grouporder, ma, mb), dtype=int)

        for a in range(self.basedegree):
            a_gen = self.Agenlabels[a]
            # a_inv = (a + int(self.basedegree/2)) % self.basedegree
            a_inv = self.find_inverse(a_gen, self.Agenlabels)
            a_gen_inv = self.Agenlabels[a_inv]
            for b in range(self.basedegree):
                b_gen = self.Bgenlabels[b]
                # b_inv = (b + int(self.basedegree/2)) % self.basedegree
                b_inv = self.find_inverse(b_gen, self.Bgenlabels)
                b_gen_inv = self.Bgenlabels[b_inv]
                matrix1 = np.zeros(((self.basedegree **2) * self.grouporder, 2 * self.grouporder), dtype=int)
                matrix2 = np.zeros(((self.basedegree **2) * self.grouporder, 2* self.grouporder), dtype=int)
                for i in range(self.grouporder):
                    # for V00 and V11
                    aib = self.groupstruct[a_gen][self.groupstruct[i][b_gen]]
                    aib_inv = self.groupstruct[a_gen_inv][self.groupstruct[i][b_gen_inv]]
                    faceidx_1 = i * self.basedegree * self.basedegree + a * self.basedegree + b
                    faceidx_2 = aib_inv * self.basedegree * self.basedegree  + a_inv * self.basedegree + b_inv
                    matrix1[faceidx_1, i]=1
                    matrix1[faceidx_1, aib + self.grouporder]=1
                    matrix1[faceidx_2, aib_inv] =1
                    matrix1[faceidx_2, i + self.grouporder]=1

                    #for V10 and V01
                    ainv_i = self.groupstruct[a_gen_inv][i]
                    i_binv = self.groupstruct[i][b_gen_inv]
                    faceidx_3 = ainv_i * (self.basedegree ** 2) + a_inv * self.basedegree + b
                    faceidx_4 = i_binv * (self.basedegree ** 2) + a * self.basedegree + b_inv
                    matrix2[faceidx_3, i] =1
                    matrix2[faceidx_3, self.groupstruct[a_gen_inv][self.groupstruct[i][b_gen]] + self.grouporder] =1
                    matrix2[faceidx_4, i + self.grouporder] =1
                    matrix2[faceidx_4, self.groupstruct[a_gen][self.groupstruct[i][b_gen_inv]]] =1

                matrix1 = np.einsum('a, b, fv -> fvab', HA[a], HB[b], matrix1)
                matrix2 = np.einsum('a, b, fv -> fvab', HA[a], HB[b], matrix2)
                mat1 += matrix1
                mat2 += matrix2

        if reshape:
            return mat1.reshape(((self.basedegree **2) * self.grouporder, 2 * self.grouporder* ma * mb)), mat2.reshape(((self.basedegree **2) * self.grouporder, 2 * self.grouporder * ma *mb))
        else:
            return mat1, mat2





    def build_PK_parity(self,
                        HA:np.array,
                        HB:np.array,
                        ma:int, 
                        mb:int):
        
        tann_left2faces = self.leftedge2faces(HB, mb=mb, reshape=True)
        tann_left2vertex = self.vertex2leftedges(HA, ma=ma, mb=mb, reshape=True)
        tann_right2faces = self.rightedge2faces(HA, ma=ma, reshape=True)
        tann_right2vertex = self.vectex2rightedges(HB, ma=ma, mb=mb, reshape=True)
        PKX = np.concatenate((tann_right2faces, tann_right2vertex), axis=1)
        PKZ = np.concatenate((tann_left2faces, tann_left2vertex), axis=1)

        return PKX, PKZ
    
    def build_DV_parity(self,
                        HA:np.array,
                        HB:np.array,
                        ma:int,
                        mb:int):
        tann_left2faces = self.leftedge2faces(HB, mb=mb, reshape=True)
        tann_left2vertex = self.vertex2leftedges(HA, ma=ma, mb=mb, reshape=True)
        tann_right2faces = self.rightedge2faces(HA, ma=ma, reshape=True)
        tann_right2vertex = self.vectex2rightedges(HB, ma=ma, mb=mb, reshape=True)
        dvz = np.concatenate((tann_left2faces, tann_right2faces), axis=0)
        dvx = np.concatenate((tann_left2vertex, tann_right2vertex), axis=0)
        return dvx.transpose(), dvz.transpose()
    

    def build_qtann_parity(self,
                            HA:np.array,
                            HB:np.array,
                            ma:int,
                            mb:int):
        
        qtann_x, qtann_z = self.vertices2faces(HA=HA, HB=HB, ma=ma, mb=mb, reshape=True)
        return qtann_x.transpose(), qtann_z.transpose()


    
    def check_css(self,
                  hx: Union[np.array, sparse.csc_matrix],
                  hz: Union[np.array, sparse.csc_matrix],
                  sparse: bool=False):
        if sparse:
            T = np.mod(hx._mul_sparse_matrix(hz.transpose()).toarray(), 2)
            print(f'the number of entry return 1 after mod 2: {print(T[T ==1])}')
            assert len(T[T ==1]) == 0 # check if The CSS condition is fulfilled.

        else:
            T = np.mod(hx @ hz.transpose(),2)
            print(f'the number of entry return 1 after mod 2: {print(T[T  ==1])}')
            assert len(T[T ==1]) == 0 # check if The CSS condition is fulfilled. 


    def check_density(self,
                    hx: Union[np.array, sparse.csc_matrix],
                    hz: Union[np.array, sparse.csc_matrix],
                    sparse: bool=False):
        

        Z_row = np.count_nonzero(hz, axis=1)
        Z_col = np.count_nonzero(hz, axis=0)
        # print(len(Z_row))
        print(f'the maximum weight given Z stabilizer: {np.max(Z_row)} ')
        print(f'the maximum number of Z stabilizers on a given qubit: {np.max(Z_col)}')

        X_row = np.count_nonzero(hx, axis=1)
        X_col = np.count_nonzero(hx, axis=0)
        print(f'the maximum weight given X stabilizer: {np.max(X_row)}')
        print(f'the maximum number of X stabilizers on a given qubit: {np.max(X_col)}')