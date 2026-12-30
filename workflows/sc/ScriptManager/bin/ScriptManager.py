#!/usr/bin/env python
#coding=utf-8
from __future__ import unicode_literals
from scriptmanager.utils import parseJson,CFG_DIR, LIB_DIR
from scriptmanager.script import Script, SCRIPT_CFG
from scriptmanager.server import CUR_SERVER, ALL_SERVER
import os,sys

def getScriptPath():
    """return all latest script path."""
    scriptPath={}
    cfg = parseJson(os.path.join(CFG_DIR, 'scripts.json'))
    for category in cfg:
        for script in cfg[category]:
            scriptPath["%s-%s" %(category, script)] = os.path.join(LIB_DIR,cfg[category][script]["mainScriptName"])
    return scriptPath

def readScriptCfg():
    """read SCRIPT_CFG under current script path."""
    pathInEnv = {}
    if os.path.exists(os.path.join(os.path.dirname(sys.argv[0]), SCRIPT_CFG)):
        script = Script(os.path.join(os.path.dirname(sys.argv[0])))
        if CUR_SERVER in script.pathInEnv:
            for name in script.pathInEnv[CUR_SERVER]:
                pathInEnv[name] = script.pathInEnv[CUR_SERVER][name]
    return pathInEnv

SCRIPT_PATH = getScriptPath()
PATH_IN_ENV = readScriptCfg()

if __name__ == "__main__":
    from scriptmanager.utils import *
    from scriptmanager.user import users
    from scriptmanager.script import scriptmanager
    from scriptmanager.server import servers
    from optparse import OptionParser
    import sys, shutil

    logger = logging.getLogger("ScriptManager")
    logger.setLevel(logging.DEBUG)
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s")

    #logFile
    if not os.path.exists(os.path.join(LOG_DIR, 'run.log')):
       os.mknod(os.path.join(LOG_DIR, 'run.log')) 
    fh = logging.FileHandler(os.path.join(LOG_DIR, 'run.log'), mode='a', encoding='utf-8')
    fh.setFormatter(formatter)
    fh.setLevel(logging.INFO)
    logger.addHandler(fh)

    #console
    ch = logging.StreamHandler()
    ch.setFormatter(formatter)
    ch.setLevel(logging.WARNING)
    logger.addHandler(ch)

    COMMANDS = {
        "addCategory": {"group": ["category", "develop"] },
        "addUser": {"group": ["user", "develop"] },
        "addServer": {"group": ["server", "develop"] },
        "addScript": {"group": ["script", "develop"] },
        #"changeOwnerPassword": {"group": ["server", "migrate"] },
        "changePassword": {"group": ["user", "develop"] },
        #"changeServerOwner": {"group": ["server", "migrate"] },
        "changeStatus": {"group": ["user", "develop"] },      
        "checkDependency": {"group": ["script", "migrate"] },
        "checkPathInEnv": {"group": ["script", "migrate"] },
        "cloneScript": {"group": ["script", "develop"] },
        "infoScript": {"group": ["script", "base"] },
        "initScript": {"group": ["script", "develop"] },
        "listCategory": {"group": ["category", "base"] },
        "listDependent": {"group": ["script", "migrate"] },
        "listPackage": {"group": ["script", "migrate"] },
        "listPriviledge": {"group": ["user", "management"] },
        "listServer": {"group": ["server", "migrate"] },
        "listScript": {"group": ["script", "base"] },
        "listUser": {"group": ["user", "management"] },
        "removeAllVersions": {"group": ["script", "develop"] },
        "removeCategory": {"group": ["category", "develop"] },
        "removeServer": {"group": ["server", "migrate"] },
        "removeScript": {"group": ["script", "develop"] },
        "removeUser": {"group": ["user", "management"] },
        "renameCategory": {"group": ["category", "develop"] },
        "renameUser": {"group": ["user", "management"] },
        "renameCategory": {"group": ["category", "develop"] },
        "renameServer": {"group": ["server", "migrate"] },
        "renameScript": {"group": ["script", "develop"] },
        "searchScript": {"group": ["script", "base"] },
        "setCurServer": {"group": ["server", "migrate"] },
    }

    if len(sys.argv)==1 or sys.argv[1]=="-h":
        print("""%s command [options]
base commands:
%s

Note: use -a to see all commands. use `%s commandName` to see options of each command.
""" %(sys.argv[0], '\n'.join([ '\t'+cmd for cmd in sorted(COMMANDS.keys()) if "base" in COMMANDS[cmd]["group"] ]), sys.argv[0] ))

    elif sys.argv[1]=="-a":
        print("""%s command [options]
all commands:
%s

Note: use `%s commandName` to see options of each command.
""" %(sys.argv[0], '\n'.join([ '\t'+cmd for cmd in sorted(COMMANDS.keys())]), sys.argv[0] ))

    elif sys.argv[1] == "addCategory" :
        parser = OptionParser(usage="""%prog addCategory [options]""")
        parser.add_option('-p', dest='path', help='a directory containing category config')
        opts, args = parser.parse_args()

        if not opts.path: 
            parser.print_help()
            sys.exit()

        scriptmanager.addCategory(opts.path)


    elif sys.argv[1] == "addUser" :
        from scriptmanager.user import DEFAULT_PASSWORD
        parser = OptionParser(usage="""%prog addUser [options]""")
        parser.add_option('-u', dest='username', help='the username to be add')
        parser.add_option('-p', dest='password', default=DEFAULT_PASSWORD, help="new user's password [default: %default]")
        parser.add_option('-s', dest='status', default="normal", help="new user's status, normal/admin [default: %default]")
        opts, args = parser.parse_args()

        if not opts.username: 
            parser.print_help()
            sys.exit()

        users.addUser(opts.username, opts.password, opts.status)

    elif sys.argv[1] == "addServer" :
        parser = OptionParser(usage="""%prog addServer [options]""")
        parser.add_option('-s', dest='servername', help='the servername to be add')
        #parser.add_option('-o', dest='owner', help='the owner of the ScriptManager in the new server')
        #parser.add_option('-p', dest='password', help="owner's password")
        parser.add_option('-a', dest='active', default=0, type="int", help="the active status of the new server, 0/1 [default: %default]")
        parser.add_option('-x', dest='notWithScript', action='store_true', help="don't add server in all scripts")
        parser.add_option('-y', dest='notWithOldScripts', action='store_true', help="don't add server in all old version scripts")
        opts, args = parser.parse_args()

        if not opts.servername: #or not opts.owner or not opts.password: 
            parser.print_help()
            sys.exit()

        #servers.addServer(opts.servername, opts.owner, opts.password, opts.active, opts.notWithScript, opts.notWithOldScripts)
        servers.addServer(opts.servername, opts.active, opts.notWithScript, opts.notWithOldScripts)

    elif sys.argv[1] == "addScript" :
        parser = OptionParser(usage="""%prog addScript [options]""")
        parser.add_option('-p', dest='path', help='a directory containing script and its config')
        opts, args = parser.parse_args()

        if not opts.path: 
            parser.print_help()
            sys.exit()

        scriptmanager.addScript(opts.path)


        '''elif sys.argv[1] == "changeOwnerPassword" :
            parser = OptionParser(usage="""%prog changeOwnerPassword [options]""")
            parser.add_option('-p', dest='password', help='the password of the owner')
            parser.add_option('-s', dest='servername', default="normal", help="the specified server name")
            opts, args = parser.parse_args()

            if not opts.servername or not opts.password: 
                parser.print_help()
                sys.exit()

            servers.changePassword(opts.servername, opts.password)'''


    elif sys.argv[1] == "changePassword" :
        parser = OptionParser(usage="""%prog changePassword [options]""")
        parser.add_option('-u', dest='username', help='username')
        opts, args = parser.parse_args()

        if not opts.username: 
            parser.print_help()
            sys.exit()

        users.changePassword(opts.username)


        '''elif sys.argv[1] == "changeServerOwner" :
            parser = OptionParser(usage="""%prog changeServerOwner [options]""")
            parser.add_option('-o', dest='owner', help='the owner of the ScriptManager on the specified server')
            parser.add_option('-p', dest='password', help='the password of the owner')
            parser.add_option('-s', dest='servername', default="normal", help="the specified server name")
            opts, args = parser.parse_args()

            if not opts.servername or not opts.owner or not opts.password: 
                parser.print_help()
                sys.exit()

            servers.changeOwner(opts.servername, opts.owner, opts.password)'''


    elif sys.argv[1] == "changeStatus" :
        parser = OptionParser(usage="""%prog changeStatus [options]""")
        parser.add_option('-u', dest='username', help='the username to be add')
        parser.add_option('-s', dest='status', default="normal", help="new status, normal/admin [default: %default]")
        opts, args = parser.parse_args()

        if not opts.username: 
            parser.print_help()
            sys.exit()

        users.changeStatus(opts.username, opts.status)


    elif sys.argv[1] == "checkDependency" :
        parser = OptionParser(usage="""%prog checkDependency [options]""")
        parser.add_option('-c', dest='categoryName', help='category name, if script name is specified, category name must be given')
        parser.add_option('-s', dest='scriptName', help='script name, if category name is specified, script name must be given')
        parser.add_option('-p', dest='scriptPath', help='a script path not in ScriptManager')
        parser.add_option('-r', dest='recursive', action='store_true', help='recursively check the dependencies of the script')
        opts, args = parser.parse_args()

        if (opts.categoryName and not opts.scriptName) or (not opts.categoryName and opts.scriptName): 
            parser.print_help()
            sys.exit()

        if (opts.categoryName and opts.scriptName) or opts.scriptPath:
            if opts.categoryName and opts.scriptName: 
                script = scriptmanager.getScript(opts.categoryName, opts.scriptName)
            elif opts.scriptPath:
                from scriptmanager.script import Script
                script = Script(opts.scriptPath)

            notFind = scriptmanager.checkDependency(script, recursive=opts.recursive)
            if len(notFind.keys()) and not opts.recursive:
                print("The following script is not found in ScriptManager, Please check: \n"+ '\n'.join(notFind["%s-%s" %(script.category, script.name)]))
            elif len(notFind.keys()) and opts.recursive:
                print("The following script is not found in ScriptManager, Please check: \n")
                for name in notFind:
                    print('for %s:\n%s\n' %(name, '\n'.join(notFind[name])))

        else:
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    notFind = {} # if not set notFind ={}, in the next loop notFind will contain the value of notFind from the last loop, I don't know why
                    notFind = scriptmanager.checkDependency(script, recursive=opts.recursive)
                    if len(notFind.keys()):
                        print("For script %s under category %s, not found:\n%s\n"  %(script.name, script.category, '\n'.join(notFind["%s-%s" %(script.category, script.name)])))

    elif sys.argv[1] == "checkPathInEnv" :
        parser = OptionParser(usage="""%prog checkPathInEnv [options]""")
        parser.add_option('-c', dest='categoryName', help='category name, if script name is specified, category name must be given')
        parser.add_option('-s', dest='scriptName', help='script name, if category name is specified, script name must be given')
        parser.add_option('-p', dest='scriptPath', help='a script path not in ScriptManager')
        parser.add_option('-r', dest='recursive', action='store_true', help='check the dependencies of dependencies')
        opts, args = parser.parse_args()

        if (opts.categoryName and not opts.scriptName) or (not opts.categoryName and opts.scriptName): 
            parser.print_help()
            sys.exit()

        if (opts.categoryName and opts.scriptName) or opts.scriptPath:
            if opts.categoryName and opts.scriptName:
                script = scriptmanager.getScript(opts.categoryName, opts.scriptName)
            elif opts.path:
                from scriptmanager.script import Script
                script = Script(opts.path)

            notFind = scriptmanager.checkPathInEnv(script, recursive=opts.recursive)
            if len(notFind.keys()) and not opts.recursive:
                print("The following pathInEnv is not found in the environment, Please check: \n"+ '\n'.join(notFind.keys()))
            elif len(notFind.keys()) and opts.recursive:
                print("The following pathInEnv is not found in the environment, Please check: \n")
                for path in notFind:
                    print("%s\t%s" %(path, ', '.join(notFind[path])))

        else:
            notFind = {}
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    n = scriptmanager.checkPathInEnv(script, recursive=opts.recursive)
                    for path in n:
                        notFind.setdefault(path, []).append(n[path])
                    #print("For script %s under category %s, not found:\n%s\n"  %(script.name, script.category,  '\n'.join(notFind["%s-%s" %(script.category, script.name)])))
            if len(notFind.keys()):
                print("The following pathInEnv is not found in the environment, Please check: \n")
                for path in notFind:
                    print("%s\t%s" %(path, ', '.join(notFind[path])))

    elif sys.argv[1] == "cloneScript" :
        parser = OptionParser(usage="""%prog cloneScript [options]""")
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-s', dest='scriptName', help='script name')
        parser.add_option('-p', dest='path', default=".", help='path to put clone script [default %default]')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.scriptName:
            parser.print_help()
            sys.exit()

        script = scriptmanager.getScript(opts.categoryName, opts.scriptName)
        if not os.path.exists(opts.path):
            os.makedirs(opts.path)
        shutil.copytree(script.path, os.path.join(opts.path, script.name))

    elif sys.argv[1] == "infoScript" :
        parser = OptionParser(usage="""%prog infoScript [options]""")
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-s', dest='scriptName', help='script name')
        parser.add_option('-l', dest='listOldVersions', action='store_true', help='list old versions of script')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.scriptName: 
            parser.print_help()
            sys.exit()

        script = scriptmanager.getScript(opts.categoryName, opts.scriptName)
        print(script.info())
        
        if opts.listOldVersions:
            print("old versions:")
            for oldScript in script.oldVersions():
                print(oldScript.info())

    elif sys.argv[1] == "listCategory" :
        import prettytable as pt
        tb = pt.PrettyTable()
        tb.field_names = ["category", "script number", "description"]
        for category in scriptmanager.categories.values():
            tb.add_row([category.name, len(category.scripts.keys()), category.description])
        print(tb)

    elif sys.argv[1] == "listDependent" :
        parser = OptionParser(usage="""%prog listDependent [options]""")
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-s', dest='scriptName', help='script name')
        parser.add_option('-v', dest='version', help='specify a version of the script')
        parser.add_option('-o', dest='searchInOldVersions', action='store_true', help='also search in old versions [default %default]')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.scriptName: 
            parser.print_help()
            sys.exit()
        
        dependent = scriptmanager.listDependent(opts.categoryName, opts.scriptName, version=opts.version, searchInOldVersions=opts.searchInOldVersions)
        import prettytable as pt
        tb = pt.PrettyTable()
        tb.field_names = ["script", "category", "provider", "version"]
        for script in dependent:
            tb.add_row([script.name, script.category, script.provider.name, script.version])
        print(tb)

    elif sys.argv[1] == "listPackage" :
        package = {}
        for category in scriptmanager.categories.values():
            for script in category.scripts.values():
                for language in script.package:
                    package.setdefault(language, []).extend([p for p in script.package[language] if p not in package[language]])
        for language in package:
            print(language+":")
            print('\n'.join(package[language]))
            print('')

    elif sys.argv[1] == "listPriviledge" :
        from scriptmanager.user import PRIVILEGE
        import prettytable as pt
        for status in PRIVILEGE.keys():
            print('----- status：'+status.upper()+' -----')
            tb = pt.PrettyTable()
            tb.field_names = ["priviledge", "forAll", "self", "normal", "admin", "root"]
            for privilege in PRIVILEGE[status].keys():
                if isinstance(PRIVILEGE[status][privilege], dict):
                    tb.add_row([privilege, 
                                '',
                                PRIVILEGE[status][privilege].get('self', ''),
                                PRIVILEGE[status][privilege].get('normal', ''),
                                PRIVILEGE[status][privilege].get('admin', ''),
                                PRIVILEGE[status][privilege].get('root', '')])
                else:
                    tb.add_row([privilege, PRIVILEGE[status][privilege], '', '', '', ''])
            print(tb)

    elif sys.argv[1] == "listServer" :
        import prettytable as pt
        tb = pt.PrettyTable()
        tb.field_names = ["name", "active"]
        for server in servers.servers.values():
            tb.add_row([server.name, server.active])
        print(tb)

    elif sys.argv[1] == "listScript" :
        parser = OptionParser(usage="""%prog listScript [options]""")
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-p', dest='provider', help='provider')
        opts, args = parser.parse_args()

        import prettytable as pt
        for category in scriptmanager.categories.values():
            if not opts.categoryName or category.name == opts.categoryName:
                print('----- category：'+category.name+' -----')
                tb = pt.PrettyTable()
                tb.field_names = ["script", "category", "provider", "version"]
                for script in category.scripts.values():
                    if not opts.provider or script.provider.name == opts.provider:
                        tb.add_row([script.name, script.category, script.provider.name, script.version])
                print(tb)
                print("")

    elif sys.argv[1] == "listUser" :
        import prettytable as pt
        tb = pt.PrettyTable()
        tb.field_names = ["Username", "Status"]
        for username in users.users.keys():
            tb.add_row([username, users.users[username].status])
        print(tb)

    elif sys.argv[1] == "removeAllVersions" :
        parser = OptionParser(usage="""%prog removeAllVersions [options]""")
        parser.add_option('-c', dest='categoryName', help='category name of the script to be removed')
        parser.add_option('-s', dest='scriptName', help='the script name to be removed')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.scriptName: 
            parser.print_help()
            sys.exit()

        scriptmanager.removeAllVersions(opts.categoryName, opts.scriptName)

    elif sys.argv[1] == "removeCategory" :
        parser = OptionParser(usage="""%prog removeCategory [options]""")
        parser.add_option('-n', dest='name', help='the category name to be removed')
        opts, args = parser.parse_args()

        if not opts.name : 
            parser.print_help()
            sys.exit()

        scriptmanager.removeCategory(opts.name)

    elif sys.argv[1] == "removeServer" :
        parser = OptionParser(usage="""%prog removeServer [options]""")
        parser.add_option('-s', dest='servername', help='the server name to be removed')
        parser.add_option('-x', dest='notWithScript', action='store_true', help="don't delete server in all scripts")
        parser.add_option('-y', dest='notWithOldScripts', action='store_true', help="don't delete server in all old version scripts")
        opts, args = parser.parse_args()

        if not opts.servername: 
            parser.print_help()
            sys.exit()

        servers.removeServer(opts.servername, opts.notWithScript, opts.notWithOldScripts)

    elif sys.argv[1] == "removeScript" :
        parser = OptionParser(usage="""%prog removeScript [options]""")
        parser.add_option('-c', dest='categoryName', help='category name of the script to be removed')
        parser.add_option('-s', dest='scriptName', help='the script name to be removed')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.scriptName: 
            parser.print_help()
            sys.exit()

        scriptmanager.removeScript(opts.categoryName, opts.scriptName)

    elif sys.argv[1] == "removeUser" :
        parser = OptionParser(usage="""%prog removeUser [options]""")
        parser.add_option('-u', dest='username', help='the username to be removed')
        opts, args = parser.parse_args()

        if not opts.username : 
            parser.print_help()
            sys.exit()

        users.removeUser(opts.username)

    elif sys.argv[1] == "renameCategory" :
        parser = OptionParser(usage="""%prog renameCategory [options]""")
        parser.add_option('-o', dest='oldName', help='old category name')
        parser.add_option('-n', dest='newName', help='new category name')
        opts, args = parser.parse_args()

        if not opts.oldName or not opts.newName: 
            parser.print_help()
            sys.exit()

        scriptmanager.renameCategory(opts.oldName, opts.newName)

    elif sys.argv[1] == "renameUser" :
        parser = OptionParser(usage="""%prog renameUser [options]""")
        parser.add_option('-o', dest='oldName', help='Old username')
        parser.add_option('-n', dest='newName', help='New username')
        parser.add_option('-x', dest='notWithScript', action='store_true', help="don't change provider in all scripts of this user")
        parser.add_option('-y', dest='notWithOldScripts', action='store_true', help="don't change provider in all old version scripts of this user")
        opts, args = parser.parse_args()

        if not opts.oldName or not opts.newName: 
            parser.print_help()
            sys.exit()

        users.renameUser(opts.oldName, opts.newName, opts.notWithScript, opts.notWithOldScripts)

    elif sys.argv[1] == "renameServer" :
        parser = OptionParser(usage="""%prog renameServer [options]""")
        parser.add_option('-o', dest='oldName', help='old server name')
        parser.add_option('-n', dest='newName', help='new server name')
        parser.add_option('-x', dest='notWithScript', action='store_true', help="don't change server name in all scripts")
        parser.add_option('-y', dest='notWithOldScripts', action='store_true', help="don't change server name in all old version scripts")
        opts, args = parser.parse_args()

        if not opts.oldName or not opts.newName: 
            parser.print_help()
            sys.exit()

        servers.renameServer(opts.oldName, opts.newName, opts.notWithScript, opts.notWithOldScripts)

   
    elif sys.argv[1] == "renameScript" :
        parser = OptionParser(usage="""%prog renameScript [options]""")
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-o', dest='oldName', help='old script name')
        parser.add_option('-n', dest='newName', help='new script name')
        opts, args = parser.parse_args()

        if not opts.categoryName or not opts.oldName or not opts.newName: 
            parser.print_help()
            sys.exit()

        scriptmanager.renameScript(opts.categoryName, opts.oldName, opts.newName)

    elif sys.argv[1] == "searchScript" :
        parser = OptionParser(usage="""%prog searchScript [options]""")
        parser.add_option('-c', dest='categoryName', help='limited in this category')
        parser.add_option('-p', dest='provider', help='limited in this provider')
        parser.add_option('-d', dest='description', help='query string in description')
        parser.add_option('-s', dest='scriptName', help='query string in script name')
        parser.add_option('-t', dest='tag', help='query string in tag')
        opts, args = parser.parse_args()

        if not opts.description and not opts.scriptName and not opts.tag: 
            parser.print_help()
            sys.exit()

        import re
        for category in scriptmanager.categories.values():
            if not opts.categoryName or category.name == opts.categoryName:
                for script in category.scripts.values():
                    if not opts.provider or script.provider.name == opts.provider:
                        match = {'scriptName':'', 'description': '', 'tag': []}
                        flag = False
                        if opts.scriptName and re.search(opts.scriptName, script.name):
                            match['scriptName'] = re.sub(opts.scriptName, "\033[0;33m%s\033[0m" %(opts.scriptName), script.name)
                        if opts.description and re.search(opts.description, script.description):
                            match['description'] = re.sub(opts.description, "\033[0;33m%s\033[0m" %(opts.description), script.description)
                        for i, tag in enumerate(script.tag):
                            if opts.tag and re.search(opts.tag, tag):
                                flag = True
                                match['tag'].append(re.sub(opts.tag, "\033[0;33m%s\033[0m" %(opts.tag), tag))
                            else:
                                match['tag'].append(tag) 
                        if match['scriptName'] or match['description'] or flag:
                            print("""
----- hit item -----
Name        : %s
Version     : %s
Category    : %s
ScriptType  : %s
Provider    : %s
Path        : %s
Tag         : %s
Description : %s
""" %(match['scriptName'] or script.name, script.version, script.category, script.scriptType,
                    script.provider.name, script.mainScriptPath, ', '.join(match['tag']) , match['description'] or script.description ))

    elif sys.argv[1] == "setCurServer" :
        parser = OptionParser(usage="""%prog initScript [options]""")
        parser.add_option('-s', dest='servername', help='the active server name')
        opts, args = parser.parse_args()

        if not opts.servername: 
            parser.print_help()
            sys.exit()

        servers.setCurServer(opts.servername)

    elif sys.argv[1] == "initScript" :
        parser = OptionParser(usage="""%prog initScript [options]""")
        parser.add_option('-d', dest='dir',  default=".", help='script directory [default %default]')
        parser.add_option('-c', dest='categoryName', help='category name')
        parser.add_option('-s', dest='scriptName', help='script name')
        parser.add_option('-v', dest='version', default="v1.0.0", help='script version [default %default]')
        parser.add_option('-p', dest='provider', help='provider')
        parser.add_option('-t', dest='scriptType', help='script type, perlScript/perlPackage/pythonScript/pythonPackage/shellScript/rScript')
        opts, args = parser.parse_args()

        if not opts.dir or not opts.categoryName or not opts.scriptName or not opts.scriptType or not opts.provider: 
            parser.print_help()
            sys.exit()

        from scriptmanager.script import SCRIPT_CFG_CONTENT, SCRIPT_CFG, SCRIPT_TYPE
        scriptCfgContent = SCRIPT_CFG_CONTENT
        scriptCfgContent["main"]["name"]       = opts.scriptName
        scriptCfgContent["main"]["version"]    = opts.version
        scriptCfgContent["main"]["scriptType"] = opts.scriptType
        scriptCfgContent["main"]["category"]   = opts.categoryName
        scriptCfgContent["main"]["provider"]   = opts.provider
        for server in ALL_SERVER:
            scriptCfgContent["main"]["pathInEnv"][server]  = {} 

        if not os.path.exists(os.path.join(opts.dir, opts.scriptName)):
            os.makedirs(os.path.join(opts.dir, opts.scriptName))
        writeJson(scriptCfgContent, os.path.join(opts.dir, opts.scriptName, SCRIPT_CFG))

        fh = open(os.path.join(opts.dir, opts.scriptName, opts.scriptName + SCRIPT_TYPE[opts.scriptType]), 'w')
        if opts.scriptType == "perlPackage":
            fh.write("package %s::%s::%s;" %(opts.categoryName, opts.scriptName, opts.scriptName))
        if opts.scriptType == "perlPackage" or opts.scriptType == "perlScript":
            fh.write("use ScriptManager;\n")
            fh.write("#Five variables are import:\n")
            fh.write("#$SCRIPT_PATH point to a hash contain path of all scripts in ScriptManager, eg. $SCRIPT_PATH->{'categoryName-scriptName'}\n")
            fh.write("#$LIB_DIR is the path store all scripts, eg. $LIB_DIR.'/categoryName/scriptName'\n")
            fh.write("#$PATH_IN_ENV point to a hash contain environment path defined in script.json, eg. $PATH_IN_ENV->{'name'}\n")
            fh.write("#$CUR_SERVER is the current server of this ScriptManager'}\n")
            fh.write("#$ALL_SERVER is all ScriptManager servers'}\n")
        if opts.scriptType == "pythonPackage" or opts.scriptType == "pythonScript":
            fh.write("from ScriptManager import SCRIPT_PATH, PATH_IN_ENV\n")
            fh.write("#or you can use 'from scriptmanager import SCRIPT_PATH as s' for shortcut\n")
            fh.write("#from scriptmanager.utils import LIB_DIR\n")
        fh.close()

    else:
        raise Exception("command %s is not defined!" %(sys.argv[1]))

        
