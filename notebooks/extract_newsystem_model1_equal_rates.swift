import Foundation
import CoreGraphics
import CoreText

// Crop the original vector PDF: no epidemic runs and no curve reconstruction.
let input = CommandLine.arguments[1]
let output = CommandLine.arguments[2]
guard let document = CGPDFDocument(URL(fileURLWithPath: input) as CFURL), document.numberOfPages == 97 else {
    fatalError("Expected the original 97-page PDF")
}
struct Item { let source: Int; let graph: String; let phi: String; let zoom: Bool }
var items: [Item] = []
for (offset, phi) in ["0.1", "0.3", "0.5"].enumerated() {
    for (g, name) in ["ER4", "SF4", "ER8", "SF8"].enumerated() {
        items.append(Item(source: 11 + offset * 4 + g, graph: name, phi: phi, zoom: false))
    }
}
for (page, name, phi) in [(79,"ER4","0.3"),(80,"ER4","0.5"),
                           (84,"SF4","0.3"),(85,"SF4","0.5"),
                           (89,"ER8","0.3"),(90,"ER8","0.5"),
                           (93,"SF8","0.3"),(94,"SF8","0.5")] {
    items.append(Item(source: page, graph: name, phi: phi, zoom: true))
}
let url = URL(fileURLWithPath: output)
try FileManager.default.createDirectory(at: url.deletingLastPathComponent(), withIntermediateDirectories: true)
var media = CGRect(x: 0, y: 0, width: 842, height: 595)
guard let context = CGContext(url as CFURL, mediaBox: &media, nil) else { fatalError("Cannot create PDF") }

func text(_ value: String, x: CGFloat, y: CGFloat, size: CGFloat) {
    let font = CTFontCreateWithName("HiraginoSans-W3" as CFString, size, nil)
    let attrs: [NSAttributedString.Key: Any] = [
        NSAttributedString.Key(kCTFontAttributeName as String): font,
        NSAttributedString.Key(kCTForegroundColorAttributeName as String): CGColor(gray: 0, alpha: 1)
    ]
    let line = CTLineCreateWithAttributedString(NSAttributedString(string: value, attributes: attrs))
    context.textMatrix = .identity
    context.textPosition = CGPoint(x: x, y: y)
    CTLineDraw(line, context)
}

var mapping: [[String: Any]] = []
for (i, item) in items.enumerated() {
    guard let page = document.page(at: item.source) else { fatalError("Missing source page") }
    precondition(page.rotationAngle == 0)
    let box = page.getBoxRect(.mediaBox)
    // Top-left of the 2x3 figure is lambda1:lambda2=1:1, mu1:mu2=1:1.
    // Include its title, axes, labels and legend; exclude all other panels.
    let crop = CGRect(x: box.minX + box.width * 0.018,
                      y: box.minY + box.height * 0.415,
                      width: box.width * 0.328,
                      height: box.height * 0.365)
    let area = CGRect(x: 35, y: 28, width: 772, height: 480)
    let scale = min(area.width / crop.width, area.height / crop.height)
    let dest = CGRect(x: area.midX - crop.width * scale / 2,
                      y: area.midY - crop.height * scale / 2,
                      width: crop.width * scale, height: crop.height * scale)
    context.beginPDFPage(nil)
    let title = "\(item.graph) ／ Φ=\(item.phi) ／ モデル1：全隣人隔離" + (item.zoom ? " ／ 拡大図" : "")
    text(title, x: 40, y: 558, size: 19)
    text("newsystem_97.pdf の\(item.source)ページから抽出　N=100,000・初期100人・100回平均", x: 40, y: 531, size: 11)
    context.saveGState()
    context.clip(to: dest)
    context.translateBy(x: dest.minX, y: dest.minY)
    context.scaleBy(x: scale, y: scale)
    context.translateBy(x: -crop.minX, y: -crop.minY)
    context.drawPDFPage(page)
    context.restoreGState()
    text("μ₁:μ₂=1:1、λ₁:λ₂=1:1のみ。元のグラフを拡大して掲載。", x: 40, y: 14, size: 9)
    text("\(i+1)", x: 805, y: 14, size: 9)
    context.endPDFPage()
    mapping.append(["page": i+1, "source_viewer_page": item.source, "graph": item.graph,
                    "phi": item.phi, "zoom": item.zoom,
                    "crop_pdf_points": [crop.minX, crop.minY, crop.width, crop.height]])
}
context.closePDF()
guard let result = CGPDFDocument(url as CFURL), result.numberOfPages == 20 else { fatalError("Output page count") }
let metadata: [String: Any] = ["source_pdf": input, "output_pdf": output, "pages": 20,
                             "policy": "model1", "lambda_ratio": "1:1", "mu_ratio": "1:1",
                             "new_simulations": 0, "vector_extraction": true, "page_mapping": mapping]
let json = try JSONSerialization.data(withJSONObject: metadata, options: [.prettyPrinted, .sortedKeys])
try json.write(to: url.deletingLastPathComponent().appendingPathComponent("extraction.json"))
print(output)
