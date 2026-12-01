package main

import (
	"container/heap"
	"fmt"
	"math"
	"time"

	"gonum.org/v1/gonum/mat"
)

// Edge represents a directed network link in the switching fabric.
type Edge struct {
	From, To int
	Capacity float64
	BgFlow   float64 // Background cross-traffic from neighboring racks (Gbps)
}

// Network represents a 3-tier Clos / Fat-Tree data center topology.
type Network struct {
	NumNodes int
	Edges    []Edge
	C, Bg    []float64
	AdjOut   [][]int
}

// NewNetwork initializes the network graph and precomputes adjacency lists.
func NewNetwork(numNodes int, edges []Edge) *Network {
	c := make([]float64, len(edges))
	bg := make([]float64, len(edges))
	adj := make([][]int, numNodes)
	for i, e := range edges {
		c[i] = e.Capacity
		bg[i] = e.BgFlow
		adj[e.From] = append(adj[e.From], i)
	}
	return &Network{
		NumNodes: numNodes,
		Edges:    edges,
		C:        c,
		Bg:       bg,
		AdjOut:   adj,
	}
}

// BuildClosAnycast constructs a 14-node 3-tier Clos network:
// Compute Pod 1: 3 source racks Edge (0, 1, 2) -> Agg (3, 4)
// Spine/Core tier: Core (5, 6, 7, 8)
// Storage Pod 2: Agg (9, 10) -> 2 storage receivers Edge (11, 12) -> virtual Ground Sink (13)
func BuildClosAnycast() *Network {
	var edges []Edge

	// 1. Pod 1: Edge (0, 1, 2) -> Agg (3, 4) (100G nominal, 55G background load on 0->3)
	for _, u := range []int{0, 1, 2} {
		for _, v := range []int{3, 4} {
			bg := 10.0
			if u == 0 && v == 3 {
				bg = 55.0
			}
			edges = append(edges, Edge{u, v, 100.0, bg})
		}
	}

	// 2. Agg Pod 1 (3, 4) -> Core (5..8) (80G nominal, 45G background load on 3->5)
	for _, u := range []int{3, 4} {
		for _, c := range []int{5, 6, 7, 8} {
			bg := 10.0
			if u == 3 && c == 5 {
				bg = 45.0
			}
			edges = append(edges, Edge{u, c, 80.0, bg})
		}
	}

	// 3. Core (5..8) -> Agg Pod 2 (9, 10) (80G nominal, 35G background load on 8->10)
	for _, c := range []int{5, 6, 7, 8} {
		for _, v := range []int{9, 10} {
			bg := 10.0
			if c == 8 && v == 10 {
				bg = 35.0
			}
			edges = append(edges, Edge{c, v, 80.0, bg})
		}
	}

	// 4. Agg Pod 2 (9, 10) -> Storage receivers Edge (11, 12) (100G nominal, 30G background load on 10->12)
	for _, u := range []int{9, 10} {
		for _, v := range []int{11, 12} {
			bg := 10.0
			if u == 10 && v == 12 {
				bg = 30.0
			}
			edges = append(edges, Edge{u, v, 100.0, bg})
		}
	}

	// 5. Virtual links from both receivers (Edge 11, Edge 12) to the common Ground (Sink 13)
	edges = append(edges, Edge{11, 13, 130.0, 0.0}, Edge{12, 13, 130.0, 0.0})

	return NewNetwork(14, edges)
}

// DelayFunc computes the total M/M/1 Kleinrock network delay including background traffic:
// sum( (f_i + bg_i) / (C_i - f_i - bg_i) ).
func (net *Network) DelayFunc(f []float64) float64 {
	var sum float64
	for i, flow := range f {
		tot := flow + net.Bg[i]
		if tot >= net.C[i]-1e-7 || flow < 0.0 {
			return math.Inf(1)
		}
		sum += tot / (net.C[i] - tot)
	}
	return sum
}

// DelayDeriv computes the first partial derivative: dD/df_i = C_i / (C_i - f_i - bg_i)^2.
func (net *Network) DelayDeriv(f []float64) []float64 {
	d := make([]float64, len(f))
	for i, flow := range f {
		rem := math.Max(net.C[i]-flow-net.Bg[i], 1e-6)
		d[i] = net.C[i] / (rem * rem)
	}
	return d
}

// MaxTotalUtilization returns the peak link utilization percentage across the network (including background traffic).
func (net *Network) MaxTotalUtilization(f []float64) float64 {
	var maxU float64
	for i, flow := range f {
		if u := ((flow + net.Bg[i]) / net.C[i]) * 100.0; u > maxU {
			maxU = u
		}
	}
	return maxU
}

// solveKirchhoff solves Kirchhoff's nodal equations Y * U = IExt using nodal analysis.
func (net *Network) solveKirchhoff(G, IExt []float64) ([]float64, error) {
	n := net.NumNodes
	// Assemble the weighted graph Laplacian Y = A * diag(G) * A^T in O(M) time
	Y := mat.NewDense(n, n, nil)
	for j, e := range net.Edges {
		g := G[j]
		Y.Set(e.From, e.From, Y.At(e.From, e.From)+g)
		Y.Set(e.To, e.To, Y.At(e.To, e.To)+g)
		Y.Set(e.From, e.To, Y.At(e.From, e.To)-g)
		Y.Set(e.To, e.From, Y.At(e.To, e.From)-g)
	}

	// Ground the virtual sink node (U_{n-1} = 0) to ensure a unique solution
	red := n - 1
	var URed mat.VecDense
	if err := URed.SolveVec(Y.Slice(0, red, 0, red), mat.NewVecDense(red, IExt[:red])); err != nil {
		return nil, err
	}

	U := make([]float64, n)
	for i := 0; i < red; i++ {
		U[i] = URed.AtVec(i)
	}

	// Compute branch flows via Ohm's law: phi_j = G_j * (U_from - U_to)
	phi := make([]float64, len(net.Edges))
	for j, e := range net.Edges {
		phi[j] = G[j] * (U[e.From] - U[e.To])
	}
	return phi, nil
}

// lineSearch finds the optimal step size alpha using golden-section search.
func (net *Network) lineSearch(f, dir []float64) float64 {
	alphaMax := 1.0
	for i := range f {
		remCap := net.C[i] - net.Bg[i]
		if dir[i] > 1e-12 {
			alphaMax = math.Min(alphaMax, (0.9999*remCap-f[i])/dir[i])
		} else if dir[i] < -1e-12 {
			alphaMax = math.Min(alphaMax, -f[i]/dir[i])
		}
	}
	a, b := 0.0, math.Max(0.0, alphaMax)
	gr := (math.Sqrt(5) + 1) / 2
	fTest := make([]float64, len(f))

	for iter := 0; iter < 35; iter++ {
		c := b - (b-a)/gr
		d := a + (b-a)/gr
		for i := range f {
			fTest[i] = f[i] + c*dir[i]
		}
		dc := net.DelayFunc(fTest)
		for i := range f {
			fTest[i] = f[i] + d*dir[i]
		}
		dd := net.DelayFunc(fTest)
		if dc < dd {
			b = d
		} else {
			a = c
		}
	}
	return (a + b) / 2
}

// RunECMPMultiSource performs standard Equal-Cost Multi-Path routing oblivious to load and background traffic.
func (net *Network) RunECMPMultiSource(IExt []float64) ([]float64, time.Duration) {
	start := time.Now()
	f := make([]float64, len(net.Edges))
	nodeFlow := make([]float64, net.NumNodes)
	for u, val := range IExt {
		if val > 0 {
			nodeFlow[u] = val
		}
	}

	for u := 0; u < net.NumNodes-1; u++ {
		out := net.AdjOut[u]
		if len(out) == 0 || nodeFlow[u] <= 0 {
			continue
		}
		share := nodeFlow[u] / float64(len(out))
		for _, idx := range out {
			f[idx] = share
			nodeFlow[net.Edges[idx].To] += share
		}
	}
	return f, time.Since(start)
}

// RunLocalWCMP performs greedy Weighted ECMP proportional to each outgoing port's residual capacity (C_i - bg_i).
func (net *Network) RunLocalWCMP(IExt []float64) ([]float64, time.Duration) {
	start := time.Now()
	f := make([]float64, len(net.Edges))
	nodeFlow := make([]float64, net.NumNodes)
	for u, val := range IExt {
		if val > 0 {
			nodeFlow[u] = val
		}
	}

	for u := 0; u < net.NumNodes-1; u++ {
		out := net.AdjOut[u]
		if len(out) == 0 || nodeFlow[u] <= 0 {
			continue
		}
		var totalRemCap float64
		for _, idx := range out {
			totalRemCap += math.Max(net.C[idx]-net.Bg[idx], 1e-3)
		}
		for _, idx := range out {
			remCap := math.Max(net.C[idx]-net.Bg[idx], 1e-3)
			share := nodeFlow[u] * (remCap / totalRemCap)
			f[idx] = share
			nodeFlow[net.Edges[idx].To] += share
		}
	}
	return f, time.Since(start)
}

// Priority queue structures for Dijkstra's shortest path algorithm.
type item struct {
	node int
	dist float64
}
type pq []item

func (p pq) Len() int           { return len(p) }
func (p pq) Less(i, j int) bool { return p[i].dist < p[j].dist }
func (p pq) Swap(i, j int)      { p[i], p[j] = p[j], p[i] }
func (p *pq) Push(x any)        { *p = append(*p, x.(item)) }
func (p *pq) Pop() any {
	old := *p
	n := len(old)
	it := old[n-1]
	*p = old[:n-1]
	return it
}

// dijkstraMultiSource computes the All-or-Nothing (AON) flow assignment along shortest marginal delay paths.
func (net *Network) dijkstraMultiSource(weights, IExt []float64, sink int) []float64 {
	phi := make([]float64, len(net.Edges))
	for src, traffic := range IExt {
		if traffic <= 0 {
			continue
		}
		dist := make([]float64, net.NumNodes)
		pNode := make([]int, net.NumNodes)
		pEdge := make([]int, net.NumNodes)
		for i := range dist {
			dist[i] = math.Inf(1)
			pNode[i] = -1
			pEdge[i] = -1
		}
		dist[src] = 0
		h := &pq{{src, 0}}
		heap.Init(h)

		for h.Len() > 0 {
			curr := heap.Pop(h).(item)
			if curr.dist > dist[curr.node] {
				continue
			}
			if curr.node == sink {
				break
			}
			for _, eIdx := range net.AdjOut[curr.node] {
				v := net.Edges[eIdx].To
				if nd := curr.dist + weights[eIdx]; nd < dist[v] {
					dist[v] = nd
					pNode[v] = curr.node
					pEdge[v] = eIdx
					heap.Push(h, item{v, nd})
				}
			}
		}
		for curr := sink; curr != src; curr = pNode[curr] {
			phi[pEdge[curr]] += traffic
		}
	}
	return phi
}

// RunFrankWolfe implements the classical first-order conditional gradient method (Dijkstra + AON step).
func (net *Network) RunFrankWolfe(IExt []float64, sink int, tol float64, maxIter int) ([]float64, int, time.Duration) {
	start := time.Now()
	m := len(net.Edges)
	remC := make([]float64, m)
	for i := range remC {
		remC[i] = math.Max(net.C[i]-net.Bg[i], 1e-3)
	}
	f, _ := net.solveKirchhoff(remC, IExt)
	dir := make([]float64, m)
	iters := 0

	for k := 0; k < maxIter; k++ {
		iters = k + 1
		dD := net.DelayDeriv(f)
		phi := net.dijkstraMultiSource(dD, IExt, sink)
		var slope float64
		for i := 0; i < m; i++ {
			dir[i] = phi[i] - f[i]
			slope += dir[i] * dD[i]
		}
		if math.Abs(slope)/net.DelayFunc(f) < tol {
			break
		}
		alpha := net.lineSearch(f, dir)
		for i := 0; i < m; i++ {
			f[i] += alpha * dir[i]
		}
	}
	return f, iters, time.Since(start)
}

// RunKirchhoffTE implements the energetic traffic engineering algorithm based on Thomson's principle
// and generalized Kirchhoff's laws.
func (net *Network) RunKirchhoffTE(IExt []float64, tol float64, maxIter int) ([]float64, int, time.Duration) {
	start := time.Now()
	m := len(net.Edges)
	remC := make([]float64, m)
	for i := range remC {
		remC[i] = math.Max(net.C[i]-net.Bg[i], 1e-3)
	}
	f, _ := net.solveKirchhoff(remC, IExt)

	G := make([]float64, m)
	dir := make([]float64, m)
	iters := 0

	for k := 0; k < maxIter; k++ {
		iters = k + 1
		dD := net.DelayDeriv(f)
		for i := 0; i < m; i++ {
			G[i] = math.Max(f[i], 1e-9) / dD[i]
		}
		phi, _ := net.solveKirchhoff(G, IExt)

		var slope float64
		for i := 0; i < m; i++ {
			dir[i] = math.Max(phi[i], 0) - f[i]
			slope += dir[i] * dD[i]
		}
		if math.Abs(slope)/net.DelayFunc(f) < tol {
			break
		}
		alpha := net.lineSearch(f, dir)
		for i := 0; i < m; i++ {
			f[i] += alpha * dir[i]
		}
	}
	return f, iters, time.Since(start)
}
func main() {
	net := BuildClosAnycast()
	// External current vector for 14 nodes:
	// Nodes 0, 1, 2 (Edge Pod 1): +80, +70, +40 Gbps (190 Gbps total)
	// Nodes 3..12 (intermediate switches and storage receivers): 0
	// Node 13 (virtual Ground for Edge 11 and Edge 12): -190 Gbps
	IExt := []float64{
		80.0, 70.0, 40.0, // Edge 0, 1, 2
		0.0, 0.0, // Agg 3, 4
		0.0, 0.0, 0.0, 0.0, // Core 5, 6, 7, 8
		0.0, 0.0, // Agg 9, 10
		0.0, 0.0, // Edge 11, 12
		-190.0, // Sink 13 (Ground)
	}
	fECMP, tECMP := net.RunECMPMultiSource(IExt)
	fWCMP, tWCMP := net.RunLocalWCMP(IExt)
	fFW, itFW, tFW := net.RunFrankWolfe(IExt, 13, 1e-5, 2000)
	fTK, itTK, tTK := net.RunKirchhoffTE(IExt, 1e-5, 200)
	fmt.Printf("3-Tier Clos Anycast (3 sources -> 2 storage receivers, 190 Gbps + background)\n\n")
	fmt.Printf("%-26s | %-8s | %-10s | %-14s | %-15s\n",
		"Algorithm", "Iters", "Time", "Delay D(f*)", "Max Utilization")
	fmt.Println("---------------------------+----------+------------+----------------+----------------")
	fmt.Printf("%-26s | %-8d | %-10v | %-14.4f | %5.1f%%\n",
		"ECMP (Standard)", 1, tECMP.Round(time.Microsecond), net.DelayFunc(fECMP), net.MaxTotalUtilization(fECMP))
	fmt.Printf("%-26s | %-8d | %-10v | %-14.4f | %5.1f%%\n",
		"WCMP (Local Residual)", 1, tWCMP.Round(time.Microsecond), net.DelayFunc(fWCMP), net.MaxTotalUtilization(fWCMP))
	fmt.Printf("%-26s | %-8d | %-10v | %-14.6f | %5.1f%%\n",
		"Frank-Wolfe (Classical)", itFW, tFW.Round(time.Microsecond), net.DelayFunc(fFW), net.MaxTotalUtilization(fFW))
	fmt.Printf("%-26s | %-8d | %-10v | %-14.6f | %5.1f%%\n",
		"Kirchhoff-TE (Proposed)", itTK, tTK.Round(time.Microsecond), net.DelayFunc(fTK), net.MaxTotalUtilization(fTK))
	m := len(fTK)
	fmt.Printf("\nLoad distribution across the two storage receivers (Kirchhoff-TE):\n")
	fmt.Printf("-> Receiver 1 (Edge 11): %.1f Gbps\n", fTK[m-2])
	fmt.Printf("-> Receiver 2 (Edge 12, congested ingress): %.1f Gbps\n", fTK[m-1])
}
