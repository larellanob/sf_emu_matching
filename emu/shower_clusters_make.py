import ROOT
ROOT.gROOT.SetBatch(True)
import fedrarootlogon
import rootUtils as ut
from array import array
from pathlib import Path
from collections import defaultdict

from utils.cell_geometry import *

from argparse import ArgumentParser
parser = ArgumentParser()
parser.add_argument("--input_fedra",  dest="fedra_fname",  type=str, required=True)
parser.add_argument("--output_dir", dest="output_dir", type=str, required=True)
parser.add_argument("--temp_output", dest="temp_output_file", type=str, required=True)
parser.add_argument("--workdir", dest="work_dir", default="/afs/cern.ch/user/l/luarella/work-luarella/public/sf_emu_matching")
parser.add_argument("--brick", dest="brick", type=int, default=21)
parser.add_argument("--run", dest="run", type=int, default=1)
parser.add_argument("--binwidth",dest="binwidth",type=int, default=100)
parser.add_argument("--cellx", dest="cellx", type=int, default=9)
parser.add_argument("--celly", dest="celly", type=int, default=15)
parser.add_argument("--minclusters", dest="min_clusters", type=int, default=1)
parser.add_argument("--threshold", dest="threshold", type=int, default=5) # number of new tracks per bin for clustering
parser.add_argument("--maxgap",    dest="maxgap",    type=int, default=1) # max gap for clustering in xy and z
parser.add_argument("--mc", dest="is_mc", action='store_true')
args = parser.parse_args()

nbins_cell = int(10000/args.binwidth)
xi_cell, xf_cell, yi_cell, yf_cell = get_cell_borders(args.cellx, args.celly, args.brick)

print("Opening FEDRA file")    
fedra_tfile = ROOT.TFile(f"{args.fedra_fname}")
fedra_ttree = fedra_tfile.Get("tracks")
print("Fedra file: ", fedra_tfile)

def temp_tree(fedra_ttree, temp_output_file):
    h2 = {}
    for p in range(1,58):
        h2[f"h2_{args.cellx}_{args.celly}_p{p}"] = ROOT.TH2F(
            f"h2_{args.cellx}_{args.celly}_p{p}",
            f"Plate {p} Cell {args.cellx}, {args.celly} Brick {args.brick} ({args.binwidth}x{args.binwidth} #mum bins);x (#mum);y (#mum)",
            nbins_cell, xi_cell, xf_cell,
            nbins_cell, yi_cell, yf_cell
        )

    # output file
    output_tfile = ROOT.TFile(temp_output_file, "recreate")
    output_ttree = ROOT.TTree("bin_tree","Tree of stuff")
    
    run   = array('i',[0])
    brick = array('i',[0])
    cellx = array('i',[0])
    celly = array('i',[0])
    plate = array('i',[0])
    binx = array('i',[0])
    biny = array('i',[0])
    centerx = array('f',[0])
    centery = array('f',[0])
    bincontent = array('f',[0])
    v_tracks = ROOT.std.vector('int')()

    run[0]   = args.run
    brick[0] = args.brick
    cellx[0] = args.cellx
    celly[0] = args.celly
    output_ttree.Branch("run",run,"run/I")
    output_ttree.Branch("brick",brick,"brick/I")
    output_ttree.Branch("cellx", cellx,"cellx/I")
    output_ttree.Branch("celly", celly,"celly/I")
    output_ttree.Branch("plate", plate,"plate/I")
    output_ttree.Branch("binx", binx,"binx/I")
    output_ttree.Branch("biny", biny,"biny/I")
    output_ttree.Branch("centerx", centerx,"centerx/F")
    output_ttree.Branch("centery", centery,"centery/F")
    output_ttree.Branch("bincontent", bincontent,"bincontent/F")
    output_ttree.Branch("tracks",v_tracks)

    d_global_bins = defaultdict(list)
    print("will loop over FEDRA trk tree")
    for ievent, event in enumerate(fedra_ttree):
        p = event.s[0].Plate()
        global_bin = h2[f"h2_{args.cellx}_{args.celly}_p{p}"].Fill(event.sf[0].X(),event.sf[0].Y())
        d_global_bins[(p,global_bin)].append(event.t.ID())

    cells_dir = ROOT.gDirectory.mkdir(f"cells")
    cells_subdir = cells_dir.mkdir(f"c{args.cellx}_{args.celly}")
    cells_subdir.cd()
    for h in h2:
        h2[h].Write()

    for p in range(1,58):
        plate[0] = p
        # get th2f of plate p
        th2 = h2[f"h2_{args.cellx}_{args.celly}_p{p}"]
        xbins = th2.GetXaxis().GetNbins()
        ybins = th2.GetYaxis().GetNbins()

        for x in range(1,xbins+1):
            binx[0] = x
            centerx[0] = th2.GetXaxis().GetBinCenter(x)
            for y in range(1,ybins+1):
                v_tracks.clear()
                biny[0] = y
                centery[0] = th2.GetYaxis().GetBinCenter(y)
                global_bin = th2.GetBin(x,y)
                bincontent[0] = th2.GetBinContent(global_bin)
                if bincontent[0] == 0:
                    # sparse: dont fill empty bins
                    continue
                #print(f"pxy: {p}, {x}, {y}, global bin {global_bin}, content: {bincontent[0]}, tracks: {d_global_bins[(p,global_bin)]}")
                for l in d_global_bins.get((p,global_bin),[]):
                    v_tracks.push_back(l)
                output_ttree.Fill()
    print("finished looping over FEDRA trk tree")

    output_tfile.cd()
    output_ttree.Write()

temp_tree(fedra_ttree, args.temp_output_file)

# clusterize
def cluster_xy(tree, plate, threshold, maxgap=0):
    d_tup = {}
    d_tup_in_clus = {}
    d_tracks = {}
    for ev in tree:
        if ev.plate != plate:
            continue
        key = (ev.binx, ev.biny, plate)
        d_tup[key] = ev.bincontent
        d_tup_in_clus[key] = False
        d_tracks[key] = list(ev.tracks)
    l_tup = list(d_tup) # list of keys
    
    # check for adjacency between tuples ti, tj
    def is_adjacent(ti,tj,maxgap):
        if abs(tj[0]-ti[0]) < 2+maxgap and abs(tj[1]-ti[1]) < 2+maxgap:
            return True
        else:
            return False

    # grow the cluster recursively
    def grow_cluster(ti, cluster):
        for tj in l_tup:
            if d_tup_in_clus[tj]:
                continue
            if d_tup[tj] < threshold:
                # nothing to cluster
                continue
            if is_adjacent(ti, tj,maxgap):
                d_tup_in_clus[tj] = True
                cluster.append(tj)
                # recursion
                grow_cluster(tj,cluster)

    l_all_clusters = []
    for ti in l_tup:
        if d_tup_in_clus[ti]:
            # this tuple already in a cluster
            continue
        if d_tup[ti] < threshold:
            # nothing to cluster
            continue
        # if not part of existing cluster, start a new one
        cluster = [ti]
        d_tup_in_clus[ti] = True
        # grow the cluster recursively
        grow_cluster(ti, cluster)
        l_all_clusters.append(cluster)

    # transform clusters from index to real coordinates, and put
    # bincontent as 4th index in a tuple
    l_xy_clusters = []
    for c in l_all_clusters:
        xy_cluster = []
        for ci in c:
            #tup = (ax.GetBinCenter(ci[0]), ay.GetBinCenter(ci[1]), plate, d_tup[ci])
            tup = (ci[0], ci[1], plate, d_tup[ci], d_tracks[ci])
            xy_cluster.append(tup)
        l_xy_clusters.append(xy_cluster)
    return l_xy_clusters



def cluster_z(lcxyp1, lcxyp2,maxgap=0):
    '''clusterization in z. input is list of xy-clusters for two plates.

    the list of clusters 1 will "absorb" as many clusters in 2 as it
    can
    
    '''
    def is_adjacent_cluster(ci, cj, maxgap):
        for ti in ci:
            for tj in cj:
                if abs(ti[0]-tj[0]) < 2+maxgap and abs(ti[1]-tj[1]) < 2+maxgap and abs(ti[2]-tj[2]) < 2+maxgap:
                    return True
        return False

    # recursively combine adjacent clusters
    def combine_clusters(lc1,lc2):
        for i,ci in enumerate(lc1):
            for j, cj in enumerate(lc2):
                if is_adjacent_cluster(ci,cj,maxgap):
                    lc1[i] = ci+cj
                    lc2.pop(j)
                    # will keep combining until no more adjacent
                    combine_clusters(lc1,lc2)
        # exhsaused combinations. eat up whatever is left
        while len(lc2) > 0:
            for j, cj in enumerate(lc2):
                lc2.pop(j)
                lc1.append(cj)
        return lc1

    # shallow copies of the input lists, so they are not modified
    l1 = lcxyp1[:] or list(lcxyp1)
    l2 = lcxyp2[:] or list(lcxyp2)
    
    l_cluster_sum = []
    l_cluster_sum = combine_clusters(l1,l2)

    # finished
    return l_cluster_sum

# input ttree (preselection)
tfile_input = ROOT.TFile(args.temp_output_file)
ttree_input = tfile_input.Get("bin_tree")

# first, per-plate clusters in xy
xy_clus = {}
cell_xyz_clusters = []
print("Will make XY clusters")
for p in range(3,57): # FEDRA tracks cannot start in p=57, so excluded
    print(f"clustering plate {p}")
    #h2_p = histo_tfile.Get(f"cells/c{args.cellx}_{args.celly}/h2_{args.cellx}_{args.celly}_p{p}")
    thres = args.threshold
    #if h2_p.GetEntries() > 20000:
    #    thres+=1
    xy_clus[p] = cluster_xy(ttree_input, p, thres,args.maxgap)
print("Will make Z clusters")
for p in range(3,57):
    print(f"Z-clustering up to plate {p}")
    cell_xyz_clusters = cluster_z(cell_xyz_clusters, xy_clus[p],args.maxgap)

print("Clusterized  XYZ")
# the clustering is done at this point, but i want to be fancy and
# make a class
class cluster_shower():
    is_mc = False
    cell = (0,0)
    run   = 1
    brick = 21
    binning = 0
    # list of 3d-bins
    l_clusters = []
    # th2f for coordinate conversion
    th2f = ROOT.TH2F()
    # clusters in emulsion coordinates
    l_clus_emu = []
    # clusters in detector coordinates
    l_clus_det = []

    # total number of first segments (sf0)
    sum_sf0 = 0.0
    
    # initial and end plates
    p_ini = 0
    p_end = 0

    def __init__(self,clusters,x=0,y=0,binning=100, run=1, brick=21):
        # clusters are one 3d bin. list of tuples with 4 elemtents
        # (bin x, bin y, bin z, content)
        # binx and biny depend on binning argument in constructor
        # binz is plate
        # content is the number of new tracks in that bin
        self.l_clusters = clusters
        self.set_total_sf0()
        self.set_start_end_z()

        self.run = run
        self.brick = brick
        self.cell = (x,y)
        self.binning = binning

    def set_start_end_z(self):
        z_sorted = sorted(self.l_clusters,key=lambda v: v[2])
        self.p_ini = z_sorted[0][2]
        self.p_end = z_sorted[-1][2]

    def set_total_sf0(self):
        for v in self.l_clusters:
            self.sum_sf0 += v[3]

    def get_run(self):
        return self.run
    def get_brick(self):
        return self.brick
    def get_start_plate(self):
        return self.p_ini
    def get_end_plate(self):
        return self.p_end
    def get_max_plate(self):
        d_per_plate = {}
        for p in range(self.p_ini, self.p_end+1):
            d_per_plate[p] = 0
        for v in self.l_clusters:
            d_per_plate[v[2]] += v[3]
        return max(d_per_plate, key=d_per_plate.get)

    def get_content(self):
        return self.sum_sf0
    def get_nclusters(self):
        return len(self.l_clusters)
    def get_cluster(self,i):
        return self.l_clusters[i]
    def get_cluster_tracks(self,i):
        return self.l_clusters[i][4]
    def get_emu_coord(self,cluster):
        x_index = cluster[0]
        y_index = cluster[1]
        z_index = cluster[2]
        xi, xf, yi, yf = get_cell_borders(self.cell[0], self.cell[1], self.brick)
        ndiv = int(10000/self.binning)
        stepx = (xf-xi)/ndiv
        stepy = (yf-yi)/ndiv
        edgesx = [ xi+i*stepx for i in range(ndiv+1) ]
        edgesy = [ yi+i*stepy for i in range(ndiv+1) ]
        # x index is actually a bin number, from 1 to nbins+1
        # edges is a python list, from 0 to nbins
        centerx = (edgesx[x_index-1]+edgesx[x_index])/2.0
        centery = (edgesy[y_index-1]+edgesy[y_index])/2.0
        centerz = 3040000 + z_index*1015
        return centerx, centery, centerz

    def get_xy_center_at_plate(self,p):
        # returns the x, y center (in emu coordinates) for the weighted clusters in plate p

        # first we select only the clusters in plate p
        l_clus_plate_p = [ c for c in self.l_clusters if c[2] == p ]

        x_wt = 0.0
        y_wt = 0.0
        sum_tracks = 0
        # we loop over them and get a center weighted by 
        for c in l_clus_plate_p:
            sum_tracks += c[3]
            x, y, z = self.get_emu_coord(c)
            x_wt += x*c[3]
            y_wt += y*c[3]
        x_wt /= float(sum_tracks)
        y_wt /= float(sum_tracks)
        return x_wt, y_wt

    def get_boxy_dict(self,clusterid,boxy_dict={}):
        """Boxy selection

        This returns a dictionary to make a quick selection of a
        bounding box around the shower. Circumscribed cuboid, with
        sides parallel to its respective coordinate axis.

        The idea is to use the dict in a ROOT selection over the full
        FEDRA track file, with ~270k tracks. The selection should
        return around 500 tracks. The processing time goes from a few
        minutes to less than a second.
        """
        minx = 999999999
        miny = 999999999
        maxx = -1
        maxy = -1
        for i in range(self.get_nclusters()):
            clus = self.get_cluster(i)
            x,y,z = self.get_emu_coord(clus)
            z = clus[2] # actually, for z use plate, not coordinate
            nbin_half = args.binwidth/2
            if x-nbin_half < minx:
                minx = x-nbin_half
            if y-nbin_half < miny:
                miny = y-nbin_half
            if x+nbin_half > maxx:
                maxx = x+nbin_half
            if y+nbin_half > maxy:
                maxy = y+nbin_half
        # value will be tuple (minx, miny, minz, maxx, maxy, maxz
        boxy_dict[clusterid] = (minx, miny, self.get_start_plate(), maxx, maxy, self.get_end_plate())
        return boxy_dict

    def get_fedra_selection(self, full_selection=""):
        """Fully grained cluster selection
        
        This function is supposed to be used like boxy selection, but
        fits the cluster perfectly. In practice ROOT cannot take such
        a large number of selection operators, so it fails for showers
        with 100 bins/clusters or so. The boxy selection gives enough
        of a time reduction in my opinion.

        """
        # intended to be used with a single cluster
        for i in range(self.get_nclusters()):
            c = self.get_cluster(i)
            x,y,z = self.get_emu_coord(c)
            z = c[2] # actually, for z use plate, not coordinate
            nbin_half = args.binwidth/2
            selx = f"sf[0].X() > {x-nbin_half} && sf[0].X() < {x+nbin_half}"
            sely = f"sf[0].Y() > {y-nbin_half} && sf[0].Y() < {y+nbin_half}"
            selz = f"s[0].Plate() == {z}"
            sel = f"{selx} && {sely} && {selz}"
            if full_selection != "":
                full_selection += f"|| ( {sel} ) "
            else:
                full_selection += f"({sel}) "
        return full_selection

    
    def is_xyz_in_cluster(self,x,y,z):
        xyz_is_in_cluster = False
        # x, y in emulsion coordinates
        # z in plate
        half_bin = self.binning / 2.0
        for i in range(self.get_nclusters()):
            c = self.get_cluster(i)
            if z == c[2]:
                xi,yi,zi = self.get_emu_coord(c)
                if x > xi-half_bin and x < xi+half_bin and y > yi-half_bin and y < yi+half_bin:
                    xyz_is_in_cluster = True
                    break
        return xyz_is_in_cluster
        

#xi, xf, yi, yf = get_cell_borders(args.cellx, args.celly, args.brick)
h3 = ROOT.TH3F("h3",
               f"Cluster showers in cell {args.cellx},{args.celly};z (plate);x (#mum);y (#mum)",
               57, 0, 57,
               nbins_cell, xi_cell, xf_cell,
               nbins_cell, yi_cell, yf_cell
               )

print(f"Printing showers above {args.min_clusters} clusters")
print("Shower\t clusters\t startplate\t endplate\t content\t cluster 0\t\t c0 x,y,z")
d_cluster_sel = {}
n_sum_bins = 0
for i,c in enumerate(cell_xyz_clusters):
    """
    this loop does NOT make the clusters, it only makes a "boxy
    selection"
    """
    myshower = cluster_shower(c,args.cellx, args.celly, args.binwidth, run=args.run, brick=args.brick)
    if myshower.get_nclusters() >= args.min_clusters:
        c0 = myshower.get_cluster(0)
        x,y,z = myshower.get_emu_coord(c0)
        print(f"{i}\t {myshower.get_nclusters()}\t\t {myshower.get_start_plate()}\t\t {myshower.get_end_plate()}\t\t {myshower.get_content()}\t\t {c0}\t {x}, {y}, {z}")
        # fill selection string (to be used later)
        cluster_sel = ""
        cluster_sel = myshower.get_fedra_selection(cluster_sel)
        d_cluster_sel = myshower.get_boxy_dict(i,d_cluster_sel)
        n_sum_bins += myshower.get_nclusters()
        for c in range(myshower.get_nclusters()):
            clus = myshower.get_cluster(c)
            x,y,z = myshower.get_emu_coord(clus)
            #h3.Fill(clus[2], clus[0], clus[1], clus[3])
            # fill 3d histo
            h3.Fill(clus[2], x, y, clus[3])
print("now we have the rough selection, we can copy the tree")
print("")

# output ttree
output_filename = f"{args.output_dir}/cluster_{args.cellx}_{args.celly}_bin{args.binwidth}_minclus{args.min_clusters}_thres{args.threshold}_maxgap{args.maxgap}.root"
out_tfile = ROOT.TFile(output_filename,"recreate")
out_ttree = ROOT.TTree("emu_match","Matching tree, from emu fedra")

#
emu_x_ini   = array('f',[0])
emu_x_end   = array('f',[0])
emu_y_ini   = array('f',[0])
emu_y_end   = array('f',[0])
emu_z_ini   = array('i',[0])
emu_z_end   = array('i',[0])
emu_z_max   = array('i',[0])
emu_cell_x  = array('i',[0])
emu_cell_y  = array('i',[0])
emu_binning = array('i',[0])
emu_run   = array('i',[0])
emu_brick   = array('i',[0])
emu_nclusters = array('i',[0])
emu_ntracks = array('f',[0])
emu_emcevt  = ROOT.std.vector('int')()
emu_emcevt_ntracks = ROOT.std.vector('int')()
emu_purity  = array('f',[0])

emu_cell_x[0]  = args.cellx
emu_cell_y[0]  = args.celly
emu_binning[0] = args.binwidth
emu_run[0]     = args.run
emu_brick[0]   = args.brick

clus_x = ROOT.std.vector('float')()
clus_y = ROOT.std.vector('float')()
clus_z = ROOT.std.vector('float')()
clus_ntracks = ROOT.std.vector('float')()
clus_tracks = ROOT.std.vector('float')()

out_ttree.Branch("shw_nclusters", emu_nclusters, "emu_nclusters/I")
out_ttree.Branch("shw_ntracks", emu_ntracks, "emu_ntracks/F")
out_ttree.Branch("shw_x_ini", emu_x_ini, "emu_x_ini/F")
out_ttree.Branch("shw_x_end", emu_x_end, "emu_x_end/F")
out_ttree.Branch("shw_y_ini", emu_y_ini, "emu_y_ini/F")
out_ttree.Branch("shw_y_end", emu_y_end, "emu_y_end/F")
out_ttree.Branch("shw_z_ini", emu_z_ini, "emu_z_ini/I")
out_ttree.Branch("shw_z_end", emu_z_end, "emu_z_end/I")
out_ttree.Branch("shw_z_max", emu_z_max, "emu_z_max/I")
out_ttree.Branch("shw_cell_x", emu_cell_x, "emu_cell_x/I")
out_ttree.Branch("shw_cell_y", emu_cell_y, "emu_cell_y/I")
out_ttree.Branch("shw_binning", emu_binning, "emu_binning/I")
out_ttree.Branch("shw_run", emu_run, "emu_run/I")
out_ttree.Branch("shw_brick", emu_brick, "emu_brick/I")
out_ttree.Branch("shw_eMCEvt",emu_emcevt)
out_ttree.Branch("shw_eMCEvt_ntracks",emu_emcevt_ntracks)
out_ttree.Branch("shw_purity",emu_purity, "emu_purity/F")
out_ttree.Branch("clus_x",clus_x)
out_ttree.Branch("clus_y",clus_y)
out_ttree.Branch("clus_z",clus_z)
out_ttree.Branch("clus_ntracks",clus_ntracks)
out_ttree.Branch("clus_tracks",clus_tracks)

for i,c in enumerate(cell_xyz_clusters):

    emu_x_ini[0] = 0.0
    emu_x_end[0] = 0.0
    emu_y_ini[0] = 0.0
    emu_y_end[0] = 0.0
    emu_z_ini[0] = 0
    emu_z_end[0] = 0
    emu_z_max[0] = 0
    emu_nclusters[0] = 0
    emu_ntracks[0] = 0
    emu_emcevt.clear()
    emu_emcevt_ntracks.clear()
    emu_purity[0] = 0.0
    clus_x.clear()
    clus_y.clear()
    clus_z.clear()
    clus_ntracks.clear()
    clus_tracks.clear()
    
    myshower = cluster_shower(c,args.cellx, args.celly, args.binwidth, run=args.run, brick=args.brick)
    if myshower.get_nclusters() >= args.min_clusters:
        emu_nclusters[0] = myshower.get_nclusters()
        emu_ntracks[0] = myshower.get_content()
        emu_z_ini[0] = myshower.get_start_plate()
        emu_z_end[0] = myshower.get_end_plate()
        emu_z_max[0] = myshower.get_max_plate()
        emu_x_ini[0], emu_y_ini[0] = myshower.get_xy_center_at_plate(myshower.get_start_plate())
        emu_x_end[0], emu_y_end[0] = myshower.get_xy_center_at_plate(myshower.get_end_plate())
        
        for i in range(myshower.get_nclusters()):
            clus = myshower.get_cluster(i)
            clus_x.push_back(clus[0])
            clus_y.push_back(clus[1])
            clus_z.push_back(clus[2])
            clus_ntracks.push_back(clus[3])
            for trk in clus[4]:
                clus_tracks.push_back(trk)

        if args.is_mc:
            print(f"======================= SHOWER {i} ===========================")
            d_mcevt = {}
            l_trackcounter = 0
            print(f"Copying cluster {i} tree... (~?? minutes). Cluster selection:")
            print(f"TTree copied. Running over sel tree, entrie:s {tree_sel.GetEntries()} / {tree_sel.GetEntries()}")
            for ievent, event in enumerate(tree_sel):
                if myshower.is_xyz_in_cluster(event.sf[0].X(), event.sf[0].Y(), event.s[0].Plate()):
                    l_trackcounter += 1
                    if event.s[0].MCEvt() not in d_mcevt:
                        d_mcevt[event.s[0].MCEvt()] = 1
                    else:
                        d_mcevt[event.s[0].MCEvt()] += 1

            print("mc tracks in shower",l_trackcounter)
            print("\tnbins:",myshower.get_content())
            # sort d_mcevt from high to low value
            d_mcevt_sorted = sorted(d_mcevt.items(), key=lambda item: item[1], reverse=True)
            d_mcevt = dict(d_mcevt_sorted)
            print("mcevt dictionary:",d_mcevt)
            mcevt = max(d_mcevt, key=d_mcevt.get)
            print("event with most tracks:",mcevt)
            purity = d_mcevt[mcevt]/float(l_trackcounter)
            print("Purity",purity)
            emu_purity[0] = purity
            for mcevt in d_mcevt:
                emu_emcevt.push_back(mcevt)
                emu_emcevt_ntracks.push_back(d_mcevt[mcevt])
        out_ttree.Fill()
# finished looping over clusters
# write output root file
print("Finished looping over clusters. Writing output root file")
out_ttree.Write()
    
            
ROOT.gStyle.SetOptStat(0)
c = ROOT.TCanvas()
c.SetCanvasSize(1000,1000)
out_pdf = f"{args.work_dir}/emu/img/clusters_b{args.run:04d}{args.brick}_{args.cellx}_{args.celly}_bin{args.binwidth}_minclus{args.min_clusters}_thres{args.threshold}_maxgap{args.maxgap}.pdf"
c.Print(f"{out_pdf}[")

# 3d
h3.Draw("box2z")
c.Print(f"{out_pdf}")

# xz
c.SetTheta(90.0)
c.SetPhi(0.0)
c.Print(f"{out_pdf}")

# yz
c.SetTheta(0.0)
c.SetPhi(0.0)
c.Print(f"{out_pdf}")

c.Print(f"{out_pdf}]")
