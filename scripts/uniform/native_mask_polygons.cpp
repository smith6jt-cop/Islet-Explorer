#include <gdal/gdal_alg.h>
#include <gdal/ogrsf_frmts.h>
#include <arpa/inet.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    GDALAllRegister();
    auto input = static_cast<GDALDataset*>(GDALOpen(argv[1], GA_ReadOnly));
    if (!input) return 2;
    auto memory = GetGDALDriverManager()->GetDriverByName("Memory")->Create("",0,0,0,GDT_Unknown,nullptr);
    auto layer = memory->CreateLayer("positive",nullptr,wkbPolygon,nullptr);
    auto band = input->GetRasterBand(1);
    // Use the positive pixels as their own validity mask. Default 4-connectivity
    // separates corner-only contacts and traces holes at their native pixel edges.
    if (GDALPolygonize(band,band,layer,-1,nullptr,nullptr,nullptr)!=CE_None) return 3;
    std::ofstream out(argv[2],std::ios::binary);
    layer->ResetReading();
    auto count=layer->GetFeatureCount();
    auto header=htonl(static_cast<uint32_t>(count));
    out.write(reinterpret_cast<char*>(&header),sizeof(header));
    while (auto feature=layer->GetNextFeature()) {
        auto geom=feature->GetGeometryRef();
        std::vector<unsigned char> bytes(geom->WkbSize());
        if (geom->exportToWkb(wkbNDR,bytes.data())!=OGRERR_NONE) return 4;
        auto size=htonl(static_cast<uint32_t>(bytes.size()));
        out.write(reinterpret_cast<char*>(&size),sizeof(size));
        out.write(reinterpret_cast<char*>(bytes.data()),bytes.size());
        OGRFeature::DestroyFeature(feature);
    }
    GDALClose(memory);
    GDALClose(input);
    std::cout << argv[1] << " " << count << "\n";
    return out.good()?0:5;
}
