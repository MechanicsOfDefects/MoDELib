/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_DispersedObstacleActor_cpp_
#define model_DispersedObstacleActor_cpp_

#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include <QColorDialog>

#include <vtkPoints.h>
#include <vtkCellArray.h>
#include <vtkPointData.h>
#include <vtkFloatArray.h>
#include <vtkUnsignedCharArray.h>
#include <vtkProperty.h>

#include <DDqtControls.h>
#include <DispersedObstacleActor.h>

namespace model
{
    namespace
    {
        const std::map<int,std::string>& speciesNames()
        {
            static const std::map<int,std::string> names{{0,"Sigma"},{1,"Void"},{2,"Loops1"},{3,"Loops2"}};
            return names;
        }

        bool isInteger(const std::string& token)
        {
            int id(0);
            std::istringstream ss(token);
            return (ss>>id) && ss.eof();
        }

        std::string speciesLabel(const std::string& token)
        {
            if(isInteger(token))
            {
                const auto iter(speciesNames().find(std::stoi(token)));
                return iter!=speciesNames().end()? iter->second : "type "+token;
            }
            return token;
        }
    }

    std::vector<DispersedObstacleActor::Obstacle> DispersedObstacleActor::readFile(const std::string& fileName)
    {
        std::ifstream file(fileName);
        if(!file.is_open())
        {
            throw std::runtime_error("Cannot open "+fileName);
        }
        std::vector<Obstacle> temp;
        std::set<std::string> labels;
        std::string line;
        size_t lineID(0);
        while(std::getline(file,line))
        {
            ++lineID;
            const size_t hash(line.find('#'));
            if(hash!=std::string::npos)
            {
                line.erase(hash);
            }
            std::istringstream ss(line);
            std::string first;
            if(!(std::istringstream(line)>>first))
            {
                continue;
            }
            Obstacle obs;
            std::string species;
            if(!(ss>>obs.P[0]>>obs.P[1]>>obs.P[2]>>obs.radius>>species)
               || !(isInteger(species) || std::isalpha(static_cast<unsigned char>(species[0])))
               || !std::isfinite(obs.radius) || obs.radius<0.0)
            {
                throw std::runtime_error(fileName+", line "+std::to_string(lineID)+": expected x y z radius species");
            }
            obs.species=speciesLabel(species);
            temp.push_back(obs);
            labels.insert(obs.species);
            if(labels.size()>64)
            {
                throw std::runtime_error(fileName+": more than 64 obstacle species, check the column order");
            }
        }
        return temp;
    }

    std::filesystem::path DispersedObstacleActor::findFile(const std::vector<std::string>& folders,const size_t& frameID)
    {
        static const std::regex pattern("dispersedObstacles_([0-9]+)\\.txt");
        std::filesystem::path below,above;
        size_t belowID(0),aboveID(std::numeric_limits<size_t>::max());
        bool foundBelow(false);
        for(const auto& folder : std::set<std::string>(folders.begin(),folders.end()))
        {
            std::error_code ec;
            for(std::filesystem::directory_iterator iter(folder,ec), end; !ec && iter!=end; iter.increment(ec))
            {
                std::smatch match;
                const std::string name(iter->path().filename().string());
                if(name.rfind("dispersedObstacles_",0)==0 && std::regex_match(name,match,pattern))
                {
                    const size_t runID(std::stoull(match[1].str()));
                    if(runID<=frameID && (!foundBelow || runID>belowID))
                    {
                        below=iter->path();
                        belowID=runID;
                        foundBelow=true;
                    }
                    else if(runID>frameID && runID<aboveID)
                    {
                        above=iter->path();
                        aboveID=runID;
                    }
                }
            }
        }
        return foundBelow? below : above;
    }

    vtkSmartPointer<vtkPolyData> DispersedObstacleActor::polyData(const std::vector<Obstacle>& obstacles,const std::map<std::string,QColor>& visibleColors)
    {
        vtkNew<vtkPoints> points;
        vtkNew<vtkCellArray> vertices;
        vtkNew<vtkFloatArray> radius;
        vtkNew<vtkUnsignedCharArray> colors;
        radius->SetName("radius");
        colors->SetName("colors");
        colors->SetNumberOfComponents(3);
        for(const auto& obs : obstacles)
        {
            const auto iter(visibleColors.find(obs.species));
            if(iter!=visibleColors.end())
            {
                const vtkIdType pointID(points->InsertNextPoint(obs.P.data()));
                vertices->InsertNextCell(1,&pointID);
                radius->InsertNextValue(obs.radius);
                const unsigned char rgb[3]={static_cast<unsigned char>(iter->second.red()),
                                            static_cast<unsigned char>(iter->second.green()),
                                            static_cast<unsigned char>(iter->second.blue())};
                colors->InsertNextTypedTuple(rgb);
            }
        }
        auto temp(vtkSmartPointer<vtkPolyData>::New());
        temp->SetPoints(points);
        temp->SetVerts(vertices);
        temp->GetPointData()->AddArray(radius);
        temp->GetPointData()->AddArray(colors);
        return temp;
    }

    void DispersedObstacleActor::setSphereShader(vtkPointGaussianMapper* const mapper)
    {
        mapper->SetSplatShaderCode(
            "//VTK::Color::Impl\n"
            "float dist = dot(offsetVCVSOutput.xy,offsetVCVSOutput.xy);\n"
            "if (dist > 1.0) {\n"
            "  discard;\n"
            "} else {\n"
            "  float scale = (1.0 - dist);\n"
            "  ambientColor *= scale;\n"
            "  diffuseColor *= scale;\n"
            "}\n");
    }

    QColor DispersedObstacleActor::defaultColor(const std::string& name,const size_t& k)
    {
        static const std::map<std::string,QColor> named{{"Sigma",QColor(214,39,40)},
                                                        {"Void",QColor(31,119,180)},
                                                        {"Loops1",QColor(44,160,44)},
                                                        {"Loops2",QColor(255,127,14)}};
        static const std::vector<QColor> palette{QColor(148,103,189),QColor(140,86,75),QColor(227,119,194),
                                                 QColor(127,127,127),QColor(188,189,34),QColor(23,190,207)};
        const auto iter(named.find(name));
        return iter!=named.end()? iter->second : palette[k%palette.size()];
    }

    void DispersedObstacleActor::setButtonColor(QPushButton* const button,const QColor& color)
    {
        button->setStyleSheet(QString("background-color: %1;").arg(color.name()));
        button->setProperty("obstacleColor",color);
    }

    DispersedObstacleActor::DispersedObstacleActor(vtkGenericOpenGLRenderWindow* const renWin,vtkRenderer* const renderer,const std::vector<std::string>& folders_in) :
    /* init */ renderWindow(renWin)
    /* init */,folders(folders_in)
    /* init */,mainLayout(new QGridLayout(this))
    /* init */,showObstacles(new QCheckBox(this))
    /* init */,obstacleBox(nullptr)
    /* init */,styleBox(new QComboBox(this))
    /* init */,pointSizeBox(new QSpinBox(this))
    /* init */,radiusScaleEdit(new QLineEdit("1"))
    /* init */,opacitySlider(new QSlider(Qt::Horizontal,this))
    /* init */,speciesBox(nullptr)
    /* init */,speciesLayout(nullptr)
    /* init */,status(new QLabel(this))
    /* init */,displayed(vtkSmartPointer<vtkPolyData>::New())
    /* init */,pointMapper(vtkSmartPointer<vtkPolyDataMapper>::New())
    /* init */,pointActor(vtkSmartPointer<vtkActor>::New())
    /* init */,sphereMapper(vtkSmartPointer<vtkPointGaussianMapper>::New())
    /* init */,sphereActor(vtkSmartPointer<vtkActor>::New())
    {
        showObstacles->setChecked(true);
        obstacleBox=controls::box("Dispersed obstacles", this,
                                  "Show the obstacles of the DispersedObstacles physics, read from config/dispersedObstacles_<runID>.txt. Each obstacle is one point.",
                                  showObstacles);
        auto* obstacleLayout(controls::grid(obstacleBox));
        styleBox->addItem("Points (fixed screen size)");
        styleBox->addItem("Spheres (obstacle radius)");
        pointSizeBox->setRange(1,50);
        pointSizeBox->setValue(5);
        opacitySlider->setRange(0,10);
        opacitySlider->setValue(10);
        controls::field(obstacleLayout,0,"Draw as",styleBox,
                        "Points keep the same size on screen at every zoom and are the cheapest. Spheres are drawn at each obstacle's radius times the radius scale.");
        controls::field(obstacleLayout,1,"Point size (px)",pointSizeBox,"Screen size of each obstacle in Points mode.");
        controls::field(obstacleLayout,2,"Radius scale",radiusScaleEdit,"Multiplier on the obstacle radius in Spheres mode. Press Enter to apply.");
        controls::field(obstacleLayout,3,"Opacity",opacitySlider,"Obstacle opacity from transparent (0) to opaque (10).");
        status->setWordWrap(true);
        obstacleLayout->addWidget(status,4,0,1,2);

        speciesBox=controls::box("Species", this, "Show, hide and color each obstacle species.");
        speciesLayout=controls::grid(speciesBox);

        mainLayout->addWidget(obstacleBox,0,0);
        mainLayout->addWidget(speciesBox,1,0);
        mainLayout->setRowStretch(2,1);
        this->setLayout(mainLayout);

        pointMapper->SetInputData(displayed);
        pointMapper->SetScalarModeToUsePointFieldData();
        pointMapper->SelectColorArray("colors");
        pointMapper->SetColorModeToDirectScalars();
        pointMapper->ScalarVisibilityOn();
        pointActor->SetMapper(pointMapper);
        pointActor->GetProperty()->SetRenderPointsAsSpheres(true);

        sphereMapper->SetInputData(displayed);
        sphereMapper->SetScaleArray("radius");
        sphereMapper->SetScalarModeToUsePointFieldData();
        sphereMapper->SelectColorArray("colors");
        sphereMapper->SetColorModeToDirectScalars();
        sphereMapper->ScalarVisibilityOn();
        sphereMapper->EmissiveOff();
        setSphereShader(sphereMapper);
        sphereActor->SetMapper(sphereMapper);

        renderer->AddActor(pointActor);
        renderer->AddActor(sphereActor);

        connect(showObstacles,SIGNAL(stateChanged(int)),this,SLOT(modify()));
        connect(styleBox,SIGNAL(currentIndexChanged(int)),this,SLOT(modify()));
        connect(pointSizeBox,SIGNAL(valueChanged(int)),this,SLOT(modify()));
        connect(radiusScaleEdit,SIGNAL(returnPressed()),this,SLOT(modify()));
        connect(opacitySlider,SIGNAL(valueChanged(int)),this,SLOT(modify()));

        status->setText("No frame loaded.");
        applySettings();
    }

    void DispersedObstacleActor::updateConfiguration(const size_t& frameID)
    {
        const std::filesystem::path file(findFile(folders,frameID));
        if(file.empty())
        {
            if(obstacles.empty() && loadedFile.empty() && displayed->GetNumberOfPoints()==0)
            {
                status->setText("No dispersedObstacles_<runID>.txt file found.");
                return;
            }
            obstacles.clear();
            loadedFile.clear();
            status->setText("No dispersedObstacles_<runID>.txt file found.");
        }
        else
        {
            std::error_code ec;
            const auto time(std::filesystem::last_write_time(file,ec));
            if(file==loadedFile && !ec && time==loadedTime)
            {
                return;
            }
            try
            {
                obstacles=readFile(file.string());
                loadedFile=file;
                loadedTime=time;
                status->setText(QString("%1 obstacles from %2").arg(obstacles.size()).arg(QString::fromStdString(file.filename().string())));
            }
            catch(const std::exception& error)
            {
                obstacles.clear();
                loadedFile.clear();
                status->setText(QString::fromStdString(error.what()));
            }
        }
        updateSpeciesRows();
        updateDisplay();
    }

    void DispersedObstacleActor::updateSpeciesRows()
    {
        std::map<std::string,size_t> counts;
        for(const auto& obs : obstacles)
        {
            counts[obs.species]++;
        }
        for(const auto& pair : counts)
        {
            if(speciesRows.find(pair.first)==speciesRows.end())
            {
                const int row(static_cast<int>(speciesRows.size()));
                SpeciesRow newRow{new QCheckBox(QString::fromStdString(pair.first)),new QPushButton(),new QLabel()};
                newRow.show->setChecked(true);
                newRow.color->setFixedWidth(48);
                setButtonColor(newRow.color,defaultColor(pair.first,speciesRows.size()));
                speciesLayout->addWidget(newRow.show,row,0);
                speciesLayout->addWidget(newRow.color,row,1);
                speciesLayout->addWidget(newRow.count,row,2);
                connect(newRow.show,SIGNAL(stateChanged(int)),this,SLOT(updateDisplay()));
                QPushButton* const button(newRow.color);
                connect(button,&QPushButton::clicked,this,[this,button]()
                {
                    const QColor color(QColorDialog::getColor(button->property("obstacleColor").value<QColor>(),this));
                    if(color.isValid())
                    {
                        setButtonColor(button,color);
                        updateDisplay();
                    }
                });
                speciesRows.emplace(pair.first,newRow);
            }
        }
        for(auto& pair : speciesRows)
        {
            const auto iter(counts.find(pair.first));
            pair.second.count->setText(QString::number(iter!=counts.end()? iter->second : 0));
        }
    }

    void DispersedObstacleActor::updateDisplay()
    {
        std::map<std::string,QColor> visibleColors;
        for(const auto& pair : speciesRows)
        {
            if(pair.second.show->isChecked())
            {
                visibleColors.emplace(pair.first,pair.second.color->property("obstacleColor").value<QColor>());
            }
        }
        displayed=polyData(obstacles,visibleColors);
        pointMapper->SetInputData(displayed);
        sphereMapper->SetInputData(displayed);
        if(renderWindow->GetReadyForRendering())
        {
            renderWindow->Render();
        }
    }

    void DispersedObstacleActor::modify()
    {
        applySettings();
        if(renderWindow->GetReadyForRendering())
        {
            renderWindow->Render();
        }
    }

    void DispersedObstacleActor::applySettings()
    {
        const bool spheres(styleBox->currentIndex()==1);
        bool ok(false);
        const double scale(radiusScaleEdit->text().toDouble(&ok));
        const bool validScale(ok && std::isfinite(scale) && scale>0.0);
        radiusScaleEdit->setStyleSheet(validScale? "" : "QLineEdit { border: 1px solid #c44; }");
        if(validScale)
        {
            sphereMapper->SetScaleFactor(scale);
        }
        pointSizeBox->setEnabled(!spheres);
        radiusScaleEdit->setEnabled(spheres);
        pointActor->SetVisibility(showObstacles->isChecked() && !spheres);
        sphereActor->SetVisibility(showObstacles->isChecked() && spheres);
        pointActor->GetProperty()->SetPointSize(pointSizeBox->value());
        pointActor->GetProperty()->SetOpacity(opacitySlider->value()/10.0);
        sphereActor->GetProperty()->SetOpacity(opacitySlider->value()/10.0);
    }

    size_t DispersedObstacleActor::numberOfObstacles() const
    {
        return obstacles.size();
    }

    size_t DispersedObstacleActor::numberOfDisplayedObstacles() const
    {
        return static_cast<size_t>(displayed->GetNumberOfPoints());
    }
}
#endif
