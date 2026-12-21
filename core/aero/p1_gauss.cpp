#include "aero/p1_gauss.hpp"
namespace uvlas::aero::detail::p1 {
namespace {
// Floor of each [0,1] abscissa and weight, in units of 2^e.
// The adjacent endpoint encloses the exact value. Verified separately
// against the rational Legendre Sturm sequence and moment identities.
Interval pair(const char* hex, int e) {
    Mantissa m(hex);
    return {{m, e}, {m + 1, e}};
}
} // namespace
std::span<const Node, 8> gauss8() {
    static const std::array<Node, 8> table{{
        {pair("0xa2a71a7a99ccbff95108d22c109680cc21a29317106dade00fc27b1adf0706c5", -261),
         pair("0xcf50e826501ba047c6b2e27be5179d0ef9ed8c161a1950c6e82eeb6968321dd0", -260)},
        {pair("0xd036a9b6c17c3ca62c5c813d22202d4f495ce0644a2228d454703091de2e2186", -259),
         pair("0xe3b7da98e95cacaee938c0a237e2c96e32295ade2aaad9b9dd178d0a4ce74e27", -259)},
        {pair("0xf2ed6a7cd7b4c0b876cabba0a934d37bf2e9211fab33993ddb3c893524a81cdb", -258),
         pair("0xa09e28512ab0aaa1fe0d83d2f307c38b4c0e42f5b068b1f538b7d61bc4f2cfa3", -258)},
        {pair("0xd10a6d61871976356f99e0fd3bbe73fa2fbbf15a25a7094d4ab7da28475b0d91", -257),
         pair("0xb9b1b058cc9a16f49ba9633cf7c0f079dc61ac95b3bb8cfc1eb0a884ba8d01d4", -258)},
        {pair("0x977ac94f3c7344e548330f816220c602e8220752ed2c7b595aa412ebdc527937", -256),
         pair("0xb9b1b058cc9a16f49ba9633cf7c0f079dc61ac95b3bb8cfc1eb0a884ba8d01d4", -258)},
        {pair("0xc344a560ca12cfd1e24d5117d5b2cb210345b7b8153319b08930ddb2b6d5f8c9", -256),
         pair("0xa09e28512ab0aaa1fe0d83d2f307c38b4c0e42f5b068b1f538b7d61bc4f2cfa3", -258)},
        {pair("0xe5f92ac927d0786b3a746fd85bbbfa5616d463f376bbbae57571f9edc43a3bcf", -256),
         pair("0xe3b7da98e95cacaee938c0a237e2c96e32295ade2aaad9b9dd178d0a4ce74e27", -259)},
        {pair("0xfaeac72c2b319a003577b96e9f7b4bf99ef2eb67477c9290ff81ec272907c7c9", -256),
         pair("0xcf50e826501ba047c6b2e27be5179d0ef9ed8c161a1950c6e82eeb6968321dd0", -260)},
    }};
    return table;
}
std::span<const Node, 12> gauss12() {
    static const std::array<Node, 12> table{{
        {pair("0x970e271bd17eef8cb73cbbc2959c6a058d8909f8bd3ce8f31ceb19a5781452b6", -262),
         pair("0xc13aecef536c7759d7592b47f91329beb2b0d3a435395c78c8df22146ec90513", -261)},
        {pair("0xc45e2c011dd31e087a87692d2cf7af8d6fe0f114728970e4c34bc94e1713e3e6", -260),
         pair("0xdb03015e730c0a7d19f160ac324383d201cc0e1988c1692a4b7766d4e7615025", -260)},
        {pair("0xeb9ea224ee194195a2942c5b6bb8da642ea72ff2690094657db7fb3f3cbf7431", -259),
         pair("0xa3eb92c7916c7983b880a95a759a14f6b2ceb2610c8d29845c10d084b87b3ab7", -259)},
        {pair("0xd34b0fa3f88075229522d0b25bbe324345871b2a021f2441238e56ca8c4cc3d7", -258),
         pair("0xd00b1f358d5b8f2173749e66e6d413979f49755d132943459db7a63205274728", -259)},
        {pair("0xa1d5cb7d5d398b4e93a19a9e9c60fefb338ea03c57f1fb92e6b8521553c450f8", -257),
         pair("0xef18aae12b55a8e1384e001b3f8cfd427fd8655073854b45e254243a6c853c25", -259)},
        {pair("0xdff0b40e139e37d79937824b21f0f1fdcb392d8912236687f49bca211a1e0a5b", -257),
         pair("0xff206736a7812b6498edbcfb4c9e4dd6807d36fb9b153c3ccbefe91f467558a2", -259)},
        {pair("0x9007a5f8f630e41433643eda6f0787011a63693b76ee4cbc05b21aef72f0fad2", -256),
         pair("0xff206736a7812b6498edbcfb4c9e4dd6807d36fb9b153c3ccbefe91f467558a2", -259)},
        {pair("0xaf151a4151633a58b62f32b0b1cf80826638afe1d40702368ca3d6f5561dd783", -256),
         pair("0xef18aae12b55a8e1384e001b3f8cfd427fd8655073854b45e254243a6c853c25", -259)},
        {pair("0xcb2d3c1701dfe2b75ab74bd36910736f2e9e39357f7836efb71c6a4d5ceccf0a", -256),
         pair("0xd00b1f358d5b8f2173749e66e6d413979f49755d132943459db7a63205274728", -259)},
        {pair("0xe28c2bbb623cd7cd4bad7a749288e4b37a2b1a01b2dfed735049009818681179", -256),
         pair("0xa3eb92c7916c7983b880a95a759a14f6b2ceb2610c8d29845c10d084b87b3ab7", -259)},
        {pair("0xf3ba1d3fee22ce1f7857896d2d3085072901f0eeb8d768f1b3cb436b1e8ec1c1", -256),
         pair("0xdb03015e730c0a7d19f160ac324383d201cc0e1988c1692a4b7766d4e7615025", -260)},
        {pair("0xfda3c76390ba0441cd230d10f5a98e57e9c9dbd81d0b0c5c338c53996a1faeb5", -256),
         pair("0xc13aecef536c7759d7592b47f91329beb2b0d3a435395c78c8df22146ec90513", -261)},
    }};
    return table;
}
} // namespace uvlas::aero::detail::p1
