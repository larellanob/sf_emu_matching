import ROOT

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

# clusterize
from collections import Counter
def cluster_xy(tree, plate, threshold,
               maxgap=0,
               nbins=100,
               line_fraction=0.2):
    d_tup = {}
    d_tup_in_clus = {}
    d_tracks = {}
    for ev in tree:
        if ev.plate != plate:
            continue
        key = (ev.binx, ev.biny, plate)
        if ev.bincontent >= threshold:
            d_tup[key] = ev.bincontent
            d_tup_in_clus[key] = False
            d_tracks[key] = list(ev.tracks)

    # check for anomalous straight lines and delete entire columns/rows
    col_n = Counter(x for x, y, p in d_tup)
    row_n = Counter(y for x, y, p in d_tup)
    cut = nbins*line_fraction
    d_tup = { k: v for k, v in d_tup.items()
              if row_n[k[1]] <= cut and col_n[k[0]] <= cut }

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
        # if not part of existing cluster, start a new one
        cluster = [ti]
        d_tup_in_clus[ti] = True
        # grow the cluster recursively
        grow_cluster(ti, cluster)
        l_all_clusters.append(cluster)

    # build the return
    l_xy_clusters = []
    for c in l_all_clusters:
        xy_cluster = []
        for ci in c:
            # x, y, plate, bincontent, list of tracks
            tup = (ci[0], ci[1], plate, d_tup[ci], d_tracks[ci])
            xy_cluster.append(tup)
        l_xy_clusters.append(xy_cluster)
    return l_xy_clusters

def check_xy_cluster(clus, nbins=100, line_fraction=0.2):
    '''we check xy clusters for weird stuff

    currently not checking for anything
    '''
    clean = []
    return clean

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
