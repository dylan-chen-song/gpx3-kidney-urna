import Foundation
import CoreGraphics
import ImageIO
// Lossless, native-resolution assembly. Inputs are same-sized, opaque sRGB panel PNGs.
func fail(_ s:String)->Never {FileHandle.standardError.write(Data(s.utf8));exit(2)}
let args=CommandLine.arguments
guard args.count==4,let count=Int(args[1]),(1...4).contains(count),let gap=Int(args[2]),(0...256).contains(gap) else {fail("参数错误")}
let fm=FileManager.default
func url(_ name:String)->URL{URL(fileURLWithPath:fm.currentDirectoryPath).appendingPathComponent(name)}
func load(_ i:Int)->CGImage{
 guard let s=CGImageSourceCreateWithURL(url("\(i).png") as CFURL,nil),let im=CGImageSourceCreateImageAtIndex(s,0,nil) else {fail("面板读取失败")}
 return im
}
let first=load(0), w=first.width,h=first.height,cols=count==4 ? 2:count,rows=count==4 ? 2:1
let W=w*cols+(cols-1)*gap,H=h*rows+(rows-1)*gap
guard w<=4256,h<=5200,let space=CGColorSpace(name:CGColorSpace.sRGB),let ctx=CGContext(data:nil,width:W,height:H,bitsPerComponent:8,bytesPerRow:0,space:space,bitmapInfo:CGImageAlphaInfo.noneSkipLast.rawValue) else {fail("画幅过大")}
ctx.setFillColor(gray:1,alpha:1);ctx.fill(CGRect(x:0,y:0,width:W,height:H));ctx.interpolationQuality = .none
for i in 0..<count {
 let im=load(i);guard im.width==w,im.height==h else {fail("面板尺寸不同")}
 ctx.draw(im,in:CGRect(x:(i%cols)*(w+gap),y:(rows-1-i/cols)*(h+gap),width:w,height:h))
}
guard let im=ctx.makeImage() else{fail("无法合成")}
let formats=args[3].split(separator:",")
for fmt in formats {
 let out=url("figure."+fmt)
 if fmt=="pdf"{
  var page=CGRect(x:0,y:0,width:CGFloat(W)*72/600,height:CGFloat(H)*72/600)
  guard let doc=CGContext(out as CFURL,mediaBox:&page,nil) else{fail("无法生成 PDF")}
  doc.beginPDFPage(nil);doc.interpolationQuality = .none;doc.draw(im,in:page);doc.endPDFPage();doc.closePDF()
 } else {
  let tiff=fmt=="tiff"
  guard let dest=CGImageDestinationCreateWithURL(out as CFURL,(tiff ? "public.tiff":"public.png") as CFString,1,nil) else{fail("编码器不可用")}
  var opts:[CFString:Any]=[kCGImagePropertyDPIWidth:600,kCGImagePropertyDPIHeight:600]
  if tiff{opts[kCGImagePropertyTIFFDictionary]=[kCGImagePropertyTIFFCompression:5,kCGImagePropertyTIFFResolutionUnit:2,kCGImagePropertyTIFFXResolution:600,kCGImagePropertyTIFFYResolution:600]}
  CGImageDestinationAddImage(dest,im,opts as CFDictionary)
  guard CGImageDestinationFinalize(dest) else {fail("保存失败")}
 }
}
print("\(W) \(H)")
